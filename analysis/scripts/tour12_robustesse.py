"""Tour 12 : la combinaison gagnante tient-elle ailleurs qu'a P@10 et dans le regime strict ?

Trois deplacements, tous sans reglage :
  - profondeur k de la recuperation : 1, 5, 10, 25, 50 ;
  - regime : hors famille stricte, gene V different, toutes paires du meme donneur ;
  - retrait d'un ingredient a la fois, pour dire lequel porte le gain.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
from evaluation import (masque_hors_famille_stricte, masque_hors_famille,
                        precision_par_requete, echelle_locale)             # noqa: E402
from tour5_representation import dist_cdr3_alignement, sans_cdr3           # noqa: E402
from tour7_poids_structuraux import encode_tout                            # noqa: E402
BASE = ICI.parents[1]


def macro_gain(D, pm, don, msk, k):
    idx, v = precision_par_requete(D, pm, don, k=k, masque_paires=msk)
    base = np.empty(len(idx))
    for r, i in enumerate(idx):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[idx], don[idx])])
    g = [v[cle == b].mean() / max(base[cle == b].mean(), 1e-9)
         for b in np.unique(cle) if (cle == b).sum() >= 40]
    return float(np.mean(g)), len(g)


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D_ref = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
    ga = sans_cdr3(d, ix, D, "a"); gb = sans_cdr3(d, ix, D, "b")
    la = dist_cdr3_alignement(d.cdr3_a.tolist()); lb = dist_cdr3_alignement(d.cdr3_b.tolist())
    prof = pd.read_csv(BASE / "profil_contacts.csv")
    freq = {(r.chaine, int(r.imgt)): r.frequence for r in prof.itertuples()}
    Ta, sa = encode_tout(d, "a", ix); Tb, sb = encode_tout(d, "b", ix)
    pa = np.array([freq.get(("A", p), 0.0) for p, _ in sa], dtype=np.float32)
    pb = np.array([freq.get(("B", p), 0.0) for p, _ in sb], dtype=np.float32)
    D_con = matrice_paires(Ta, pa, D) + matrice_paires(Tb, pb, D)
    ali = 39.0 * (la + lb)

    jeux = {
        "TCRdist": D_ref,
        "les trois": echelle_locale(D_con + ali),
        "sans contacts": echelle_locale(ga + gb + ali),
        "sans alignement": echelle_locale(D_con),
        "sans echelle locale": D_con + ali,
    }
    regimes = {"hors famille stricte": masque_hors_famille_stricte(va, vb),
               "gene V different": masque_hors_famille(va, vb),
               "toutes paires (meme donneur)": np.ones((len(d), len(d)), bool)}
    for rn, msk in regimes.items():
        print(f"\n=== regime : {rn} ===")
        for k in (1, 5, 10, 25, 50):
            bout = []
            for nom, Dm in jeux.items():
                g, nb = macro_gain(Dm, pm, don, msk, k)
                bout.append(f"{nom} {g:.3f}")
            print(f"  P@{k:<3} ({nb} blocs) : " + " | ".join(bout), flush=True)


if __name__ == "__main__":
    main()
