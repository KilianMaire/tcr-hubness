"""Tour 16 : l'alphabet structural, teste dans le cadre desormais valide.

Le 3Di predit par ProstT5 est aligne residu pour residu sur la sequence, donc il se place aux
MEMES emplacements IMGT. Cinq competiteurs, tous notes au gain macro dans le regime hors famille
stricte avec bootstrap apparie, plus la clusterisation :

  AA (= TCRdist)          | 3Di, poids TCRdist | 3Di, poids de contact
  AA + 3Di (somme)        | AA contacts + 3Di contacts + echelle locale

La question est simple : deux familles germinales differentes peuvent-elles presenter des
boucles de FORME voisine, que BLOSUM ne peut pas voir ?
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.cluster import AgglomerativeClustering
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import (lit_blosum, lit_matrice_3di, table_distance, encode,
                       matrice_paires)                                     # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                    # noqa: E402
from tour7_poids_structuraux import encode_tout                            # noqa: E402
BASE = ICI.parents[1]
NBOOT = 4000


def charge_3di(d, chemin):
    p = pd.read_csv(chemin)
    p["uid"] = p.name.str.rsplit("__", n=1).str[0]
    p["chain"] = p.name.str.rsplit("__", n=1).str[1]
    t = p.pivot(index="uid", columns="chain", values="pred_3di")
    e = d.copy()
    e["s3_a"] = e.uid.map(t["A"]); e["s3_b"] = e.uid.map(t["B"])
    mauvais = (e.s3_a.isna() | e.s3_b.isna()
               | (e.s3_a.str.len() != e.seq_a.str.len())
               | (e.s3_b.str.len() != e.seq_b.str.len()))
    print(f"clonotypes ecartes (3Di absent ou de longueur differente) : {int(mauvais.sum())}")
    return e[~mauvais].reset_index(drop=True)


def main():
    d0 = pd.read_csv(BASE / "corpus.csv")
    d = charge_3di(d0, BASE / "pred_3di.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    print(f"{len(d)} clonotypes gardes sur {len(d0)}, {d.pmhc.nunique()} pMHC")

    Maa, Laa, Faa = lit_blosum(); Daa, ixa = table_distance(Maa, Laa, Faa)
    M3, L3, F3 = lit_matrice_3di(); D3, ix3 = table_distance(M3, L3, F3)
    prof = pd.read_csv(BASE / "profil_contacts.csv")
    freq = {(r.chaine, int(r.imgt)): r.frequence for r in prof.itertuples()}

    Ea, wa, _ = encode(d, "seq_a", "slots_a", ixa)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ixa)
    Fa, _, _ = encode(d, "s3_a", "slots_a", ix3)
    Fb, _, _ = encode(d, "s3_b", "slots_b", ix3)
    Ta, sa = encode_tout(d, "a", ixa); Tb, sb = encode_tout(d, "b", ixa)
    Ua, _ = encode_tout(d.rename(columns={"s3_a": "seq_a_3"}), "a", ix3) if False else (None, None)
    # encode_tout lit seq_<chaine> : on lui donne une copie ou seq_a porte le 3Di
    e3 = d.copy(); e3["seq_a"], e3["seq_b"] = d.s3_a, d.s3_b
    Ua, _ = encode_tout(e3, "a", ix3); Ub, _ = encode_tout(e3, "b", ix3)
    pa = np.array([freq.get(("A", p), 0.0) for p, _ in sa], dtype=np.float32)
    pb = np.array([freq.get(("B", p), 0.0) for p, _ in sb], dtype=np.float32)

    D_aa = matrice_paires(Ea, wa, Daa) + matrice_paires(Eb, wb, Daa)
    D_3d = matrice_paires(Fa, wa, D3) + matrice_paires(Fb, wb, D3)
    D_con = matrice_paires(Ta, pa, Daa) + matrice_paires(Tb, pb, Daa)
    D_3dc = matrice_paires(Ua, pa, D3) + matrice_paires(Ub, pb, D3)
    n = lambda X: X / X[np.triu_indices(len(X), 1)].mean()
    jeux = {
        "AA (= TCRdist)": D_aa,
        "3Di, poids TCRdist": D_3d,
        "3Di, poids de contact": D_3dc,
        "AA + 3Di (poids TCRdist)": n(D_aa) + n(D_3d),
        "contacts AA + contacts 3Di": n(D_con) + n(D_3dc),
        "contacts AA + echelle locale (champion actuel)": echelle_locale(D_con),
        "contacts AA + 3Di + echelle locale": echelle_locale(n(D_con) + n(D_3dc)),
    }

    idx0, v0 = precision_par_requete(D_aa, pm, don, masque_paires=msk)
    base = np.empty(len(idx0))
    for r, i in enumerate(idx0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[idx0], don[idx0])])
    blocs = {b: np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= 40}
    rng = np.random.default_rng(20260825)
    tir = {b: rng.integers(0, len(i), (NBOOT, len(i))) for b, i in blocs.items()}
    gm = lambda v: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                  for i in blocs.values()]))

    def boot(v):
        o = np.empty(NBOOT)
        for t in range(NBOOT):
            o[t] = np.mean([v[i[tir[b][t]]].mean() / max(base[i[tir[b][t]]].mean(), 1e-9)
                            for b, i in blocs.items()])
        return o

    b0 = boot(v0); g0 = gm(v0)
    print(f"\n=== recuperation, gain macro P@10, regime hors famille stricte "
          f"({len(blocs)} blocs) ===")
    print(f"{'AA (= TCRdist)':46s} {g0:.4f}")
    lignes = []
    for nom, Dm in jeux.items():
        if nom == "AA (= TCRdist)":
            continue
        _, v = precision_par_requete(Dm, pm, don, masque_paires=msk)
        diff = boot(v) - b0
        lo, hi = np.percentile(diff, [2.5, 97.5])
        print(f"{nom:46s} {gm(v):.4f} delta {gm(v)-g0:+.4f} [{lo:+.4f};{hi:+.4f}]"
              + ("  <-- IC exclut zero" if lo > 0 else ""), flush=True)
        lignes.append(dict(methode=nom, gain=gm(v), delta=gm(v) - g0, ic_bas=lo, ic_haut=hi))

    print("\n=== clusterisation, lien moyen dans chaque donneur, contre le pMHC ===")
    for nom, Dm in jeux.items():
        A, Mi, P = [], [], []
        for g in np.unique(don):
            i = np.where(don == g)[0]; y = pm[i]
            if len(set(y)) < 2 or len(i) < 50:
                continue
            S = Dm[np.ix_(i, i)].astype(np.float64); S = (S + S.T) / 2
            np.fill_diagonal(S, 0.0)
            lab = AgglomerativeClustering(n_clusters=min(len(i) - 1, 4 * len(set(y))),
                                          metric="precomputed",
                                          linkage="average").fit_predict(S)
            A.append(adjusted_rand_score(y, lab)); Mi.append(adjusted_mutual_info_score(y, lab))
            P.append(len(i))
        print(f"{nom:46s} ARI={np.average(A, weights=P):.4f} AMI={np.average(Mi, weights=P):.4f}")
    pd.DataFrame(lignes).to_csv(BASE / "tour16_3di.csv", index=False)


if __name__ == "__main__":
    main()
