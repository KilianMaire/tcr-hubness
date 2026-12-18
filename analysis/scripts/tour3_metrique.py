"""Tour 3 : apprendre la metrique position par position, au lieu de la subir.

TCRdist fixe quatre poids de boucle depuis 2017. Ici on apprend UN POIDS PAR POSITION IMGT, sur
les deux chaines, directement contre l'objectif de rangement.

Le tour de passe-passe qui rend cela facile. La distance est LINEAIRE en les poids :
    D(i,j) = somme_k  w_k * c_k(i,j)
Pour un triplet (requete i, voisin de meme pMHC p, voisin de pMHC different n), bien ranger
signifie D(i,n) > D(i,p), soit  w . [c(i,n) - c(i,p)] > 0. C'est une regression logistique SANS
constante sur les differences de contributions, avec w >= 0. On l'ajuste par descente projetee.

Validation : les triplets d'apprentissage et de test ne partagent AUCUN donneur.
Regime : hors famille germinale (les deux genes V different), le seul ou la germline n'aide pas.
"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode                  # noqa: E402
from evaluation import precision_at_k, masque_hors_famille_stricte as masque_hors_famille                # noqa: E402
BASE = ICI.parents[1]
GRAINE = 20260825


def contributions(E, D, i, j):
    """Contribution de chaque emplacement a la distance, pour des vecteurs d'indices i et j."""
    n = D.shape[0]
    Dx = np.ones((n + 1, n + 1), dtype=np.float32); Dx[:-1, :-1] = D; Dx[-1, -1] = 0.0
    Ex = np.where(E < 0, n, E).astype(np.int32)
    return Dx[Ex[i], Ex[j]]


def triplets(pm, don, msk, idx, rng, n_par_requete=12):
    """Pour chaque requete du sous-ensemble : des voisins de meme pMHC et de pMHC different,
    tous chez le MEME donneur et tous hors famille germinale."""
    I, P, N = [], [], []
    for i in idx:
        cand = np.where(msk[i] & (don == don[i]))[0]
        pos = cand[pm[cand] == pm[i]]; neg = cand[pm[cand] != pm[i]]
        if len(pos) < 2 or len(neg) < 2:
            continue
        m = min(n_par_requete, len(pos), len(neg))
        I += [i] * m
        P += list(rng.choice(pos, m, replace=False))
        N += list(rng.choice(neg, m, replace=False))
    return np.array(I), np.array(P), np.array(N)


def ajuste(X, pas=0.5, tours=400, l2=1e-4, w0=None):
    """Descente projetee sur la perte logistique de rangement, w contraint positif."""
    w = np.ones(X.shape[1], dtype=np.float64) if w0 is None else np.array(w0, float)
    for t in range(tours):
        z = X @ w
        s = 1.0 / (1.0 + np.exp(np.clip(z, -30, 30)))       # sigma(-z)
        g = -(X * s[:, None]).mean(0) + l2 * w
        w = np.maximum(w - pas * g, 0.0)
        if w.sum() > 0:
            w *= len(w) / w.sum()                            # echelle fixee, seul le profil compte
    return w


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille(va, vb)
    M, lettres, fond = lit_blosum(); D, ix = table_distance(M, lettres, fond)
    Ea, wa, sa = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, sb = encode(d, "seq_b", "slots_b", ix)
    E = np.hstack([Ea, Eb]); base_w = np.concatenate([wa, wb])
    noms = [f"A{p}.{i}" for p, i in sa] + [f"B{p}.{i}" for p, i in sb]
    print(f"{E.shape[1]} emplacements ({Ea.shape[1]} alpha + {Eb.shape[1]} beta)")

    rng = np.random.default_rng(GRAINE)
    donneurs = sorted(pd.unique(don))
    lignes, profils = [], {}
    for essai in range(2):
        appris, teste = donneurs[essai::2], donneurs[1 - essai::2]
        ia = np.where(np.isin(don, appris))[0]; it = np.where(np.isin(don, teste))[0]
        I, P, N = triplets(pm, don, msk, ia, rng)
        X = contributions(E, D, I, N) - contributions(E, D, I, P)
        print(f"\npli {essai}: apprentissage {appris}, test {teste} ; {len(X):,} triplets")
        print(f"  triplets deja bien ranges par TCRdist : {(X @ base_w > 0).mean():.4f}")
        w = ajuste(X.astype(np.float64), w0=base_w * len(base_w) / base_w.sum())
        print(f"  triplets bien ranges apres apprentissage : {(X @ w > 0).mean():.4f}")

        res = {}
        for nom, ww in (("TCRdist", base_w), ("appris", w)):
            Dm = np.zeros((len(it), len(it)), dtype=np.float32)
            n = D.shape[0]
            Dx = np.ones((n + 1, n + 1), dtype=np.float32); Dx[:-1, :-1] = D; Dx[-1, -1] = 0.0
            Ex = np.where(E[it] < 0, n, E[it]).astype(np.int32)
            for k in range(E.shape[1]):
                if ww[k]:
                    c = Ex[:, k]
                    Dm += np.float32(ww[k]) * Dx[c[:, None], c[None, :]]
            r = precision_at_k(Dm, pm[it], don[it], masque_paires=msk[np.ix_(it, it)])
            res[nom] = r
            print(f"  TEST {nom:8s} n={r['n_requetes']:4d} base={r['taux_de_base']:.4f} "
                  f"P@1={r['P@1']:.4f} P@10={r['P@10']:.4f} P@25={r['P@25']:.4f}")
        for k in ("P@1", "P@10", "P@25"):
            a, b = res["TCRdist"][k], res["appris"][k]
            print(f"    {k}: {a:.4f} -> {b:.4f}  ({100*(b-a)/a:+.1f} %)")
        profils[f"pli{essai}"] = dict(zip(noms, w.round(4)))
        lignes.append(dict(pli=essai, teste=",".join(teste),
                           **{f"ref_{k}": res["TCRdist"][k] for k in ("P@1", "P@10", "P@25")},
                           **{f"app_{k}": res["appris"][k] for k in ("P@1", "P@10", "P@25")}))
    pd.DataFrame(lignes).to_csv(BASE / "tour3_metrique.csv", index=False)
    (BASE / "tour3_poids.json").write_text(json.dumps(profils, indent=1))
    # les vingt positions les plus montees par l'apprentissage, moyenne des deux plis
    moy = {n: (profils["pli0"][n] + profils["pli1"][n]) / 2 for n in noms}
    ref = dict(zip(noms, base_w * len(base_w) / base_w.sum()))
    print("\npositions les plus renforcees (poids appris / poids TCRdist) :")
    for n in sorted(noms, key=lambda x: -moy[x])[:20]:
        print(f"  {n:10s} {ref[n]:.3f} -> {moy[n]:.3f}")


if __name__ == "__main__":
    main()
