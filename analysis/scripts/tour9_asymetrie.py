"""Tour 9 : le diagnostic du tour 8 dit que la chaine ALPHA seule fait aussi bien que TCRdist
entier, et que la beta seule est loin derriere. Un seul parametre en decoule : le rapport de
poids entre les deux chaines, que TCRdist fixe a 1.

Ce parametre a ete SUGGERE par un diagnostic lu sur le jeu entier. Le noter sur ce meme jeu
serait de la selection. On l'ajuste donc sur deux donneurs et on le note sur les deux autres,
dans les deux sens, et on rapporte les deux plis.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
from evaluation import (precision_at_k, masque_hors_famille_stricte,
                        precision_par_requete, bootstrap_apparie)          # noqa: E402
BASE = ICI.parents[1]
GRILLE = [0.0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0]


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    Da, Db = matrice_paires(Ea, wa, D), matrice_paires(Eb, wb, D)
    donneurs = sorted(pd.unique(don))

    lignes = []
    for essai in range(2):
        appris, teste = donneurs[essai::2], donneurs[1 - essai::2]
        ia = np.where(np.isin(don, appris))[0]; it = np.where(np.isin(don, teste))[0]
        best, r_best = None, -1
        print(f"\npli {essai} : apprentissage {appris}, test {teste}")
        for r in GRILLE:
            Dm = (Da + r * Db)[np.ix_(ia, ia)]
            p = precision_at_k(Dm, pm[ia], don[ia], ks=(10,),
                               masque_paires=msk[np.ix_(ia, ia)])["P@10"]
            print(f"  beta/alpha = {r:<5} P@10 apprentissage {p:.4f}")
            if p > r_best:
                best, r_best = r, p
        Dref = (Da + Db)[np.ix_(it, it)]
        Dtst = (Da + best * Db)[np.ix_(it, it)]
        i0, v0 = precision_par_requete(Dref, pm[it], don[it], masque_paires=msk[np.ix_(it, it)])
        i1, v1 = precision_par_requete(Dtst, pm[it], don[it], masque_paires=msk[np.ix_(it, it)])
        m, lo, hi = bootstrap_apparie(v0, v1)
        r0 = precision_at_k(Dref, pm[it], don[it], masque_paires=msk[np.ix_(it, it)])
        r1 = precision_at_k(Dtst, pm[it], don[it], masque_paires=msk[np.ix_(it, it)])
        print(f"  retenu beta/alpha = {best}")
        print(f"  TEST TCRdist  P@1={r0['P@1']:.4f} P@10={r0['P@10']:.4f} P@25={r0['P@25']:.4f}")
        print(f"  TEST asymetr. P@1={r1['P@1']:.4f} P@10={r1['P@10']:.4f} P@25={r1['P@25']:.4f}")
        print(f"  delta P@10 = {m:+.4f} [{lo:+.4f};{hi:+.4f}]"
              + ("  <-- IC exclut zero" if (lo > 0 or hi < 0) else ""))
        lignes.append(dict(pli=essai, teste=",".join(teste), ratio=best,
                           ref_P1=r0["P@1"], ref_P10=r0["P@10"], ref_P25=r0["P@25"],
                           asy_P1=r1["P@1"], asy_P10=r1["P@10"], asy_P25=r1["P@25"],
                           delta_P10=m, ic_bas=lo, ic_haut=hi))
    pd.DataFrame(lignes).to_csv(BASE / "tour9_asymetrie.csv", index=False)


if __name__ == "__main__":
    main()
