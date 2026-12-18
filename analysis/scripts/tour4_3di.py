"""Tour 4 : l'alphabet structural entre dans le banc.

Le 3Di predit par ProstT5 est aligne residu pour residu sur la sequence, donc il se place dans
le MEME cadre IMGT, aux MEMES emplacements. Trois competiteurs sont notes cote a cote :

  1. 3Di seul, ponderation TCRdist (CDR3 x3)      -> l'alphabet suffit-il ?
  2. fusion de rangs AA + 3Di                     -> apporte-t-il quelque chose EN PLUS ?
  3. metrique apprise sur les deux alphabets      -> 172 traits, poids appris par position,
                                                     validation croisee par donneur.

Regime : hors famille germinale STRICTE, le seul ou la germline n'aide pas.
"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import (lit_blosum, lit_matrice_3di, table_distance, encode,
                       matrice_paires)                                       # noqa: E402
from evaluation import (precision_at_k, masque_hors_famille_stricte,
                        fusion_de_rangs)                                     # noqa: E402
from tour3_metrique import contributions, triplets, ajuste, GRAINE           # noqa: E402
BASE = ICI.parents[1]


def charge_3di(d):
    """Rend une copie du corpus ou seq_a et seq_b portent le 3Di au lieu des acides amines."""
    p = pd.read_csv(BASE / "pred_3di.csv")
    p["uid"] = p.name.str.rsplit("__", n=1).str[0]
    p["chain"] = p.name.str.rsplit("__", n=1).str[1]
    t = p.pivot(index="uid", columns="chain", values="pred_3di")
    L = p.pivot(index="uid", columns="chain", values="pred_len")
    e = d.copy()
    e["s3_a"], e["s3_b"] = e.uid.map(t["A"]), e.uid.map(t["B"])
    court = ((e.s3_a.str.len() != e.seq_a.str.len())
             | (e.s3_b.str.len() != e.seq_b.str.len()))
    print(f"clonotypes dont le 3Di ne fait pas la longueur de la sequence : {int(court.sum())}")
    return e[~court].reset_index(drop=True), int(court.sum())


def main():
    d0 = pd.read_csv(BASE / "corpus.csv")
    d, ecartes = charge_3di(d0)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    print(f"{len(d)} clonotypes gardes ({ecartes} ecartes), {d.pmhc.nunique()} pMHC")

    Maa, Laa, Faa = lit_blosum(); Daa, ixa = table_distance(Maa, Laa, Faa)
    M3, L3, F3 = lit_matrice_3di(); D3, ix3 = table_distance(M3, L3, F3)

    Ea_aa, wa, sa = encode(d, "seq_a", "slots_a", ixa)
    Eb_aa, wb, sb = encode(d, "seq_b", "slots_b", ixa)
    Ea_3d, _, _ = encode(d, "s3_a", "slots_a", ix3)
    Eb_3d, _, _ = encode(d, "s3_b", "slots_b", ix3)
    base_w = np.concatenate([wa, wb])
    noms = [f"A{p}.{i}" for p, i in sa] + [f"B{p}.{i}" for p, i in sb]

    D_aa = matrice_paires(Ea_aa, wa, Daa) + matrice_paires(Eb_aa, wb, Daa)
    D_3d = matrice_paires(Ea_3d, wa, D3) + matrice_paires(Eb_3d, wb, D3)
    D_fu = fusion_de_rangs([D_aa, D_3d])

    lignes = []
    for nom, Dm in (("AA (= TCRdist)", D_aa), ("3Di seul", D_3d), ("fusion de rangs", D_fu)):
        r = precision_at_k(Dm, pm, don, masque_paires=msk)
        r.update(methode=nom, regime="hors famille stricte")
        lignes.append(r)
        print(f"{nom:18s} n={r['n_requetes']:5d} base={r['taux_de_base']:.4f} "
              f"P@1={r['P@1']:.4f} P@10={r['P@10']:.4f} P@25={r['P@25']:.4f}")

    # --- metrique apprise sur les deux alphabets ---
    E_aa = np.hstack([Ea_aa, Eb_aa]); E_3d = np.hstack([Ea_3d, Eb_3d])
    rng = np.random.default_rng(GRAINE); donneurs = sorted(pd.unique(don))
    for essai in range(2):
        appris, teste = donneurs[essai::2], donneurs[1 - essai::2]
        ia = np.where(np.isin(don, appris))[0]; it = np.where(np.isin(don, teste))[0]
        I, P, N = triplets(pm, don, msk, ia, rng)
        Xa = contributions(E_aa, Daa, I, N) - contributions(E_aa, Daa, I, P)
        Xd = contributions(E_3d, D3, I, N) - contributions(E_3d, D3, I, P)
        print(f"\npli {essai}: test {teste}, {len(Xa):,} triplets")
        for nom, X, Es, Ds in (("AA seul", Xa, [E_aa], [Daa]),
                               ("3Di seul", Xd, [E_3d], [D3]),
                               ("AA + 3Di", np.hstack([Xa, Xd]), [E_aa, E_3d], [Daa, D3])):
            w0 = base_w if X.shape[1] == len(base_w) else np.tile(base_w, 2)
            w = ajuste(X.astype(np.float64), w0=w0 * X.shape[1] / w0.sum())
            Dm = np.zeros((len(it), len(it)), dtype=np.float32); o = 0
            for E_, D_ in zip(Es, Ds):
                n_ = D_.shape[0]
                Dx = np.ones((n_ + 1, n_ + 1), dtype=np.float32)
                Dx[:-1, :-1] = D_; Dx[-1, -1] = 0.0
                Ex = np.where(E_[it] < 0, n_, E_[it]).astype(np.int32)
                for k in range(E_.shape[1]):
                    if w[o + k]:
                        c = Ex[:, k]
                        Dm += np.float32(w[o + k]) * Dx[c[:, None], c[None, :]]
                o += E_.shape[1]
            r = precision_at_k(Dm, pm[it], don[it], masque_paires=msk[np.ix_(it, it)])
            r.update(methode=f"appris {nom}", regime="hors famille stricte", pli=essai,
                     rang_triplets=float((X @ w > 0).mean()))
            lignes.append(r)
            print(f"  appris {nom:9s} n={r['n_requetes']:4d} base={r['taux_de_base']:.4f} "
                  f"P@1={r['P@1']:.4f} P@10={r['P@10']:.4f} triplets ranges "
                  f"{r['rang_triplets']:.4f}")
        r0 = precision_at_k(D_aa[np.ix_(it, it)], pm[it], don[it],
                            masque_paires=msk[np.ix_(it, it)])
        r0.update(methode="TCRdist (reference du pli)", regime="hors famille stricte", pli=essai)
        lignes.append(r0)
        print(f"  reference TCRdist  P@1={r0['P@1']:.4f} P@10={r0['P@10']:.4f}")
    pd.DataFrame(lignes).to_csv(BASE / "tour4_3di.csv", index=False)


if __name__ == "__main__":
    main()
