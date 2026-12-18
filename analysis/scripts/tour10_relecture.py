"""Tour 10 : tout relire au gain MACRO.

La mesure des tours 5 a 9 etait la precision moyenne par requete. Le tableau par epitope montre
qu'elle est dominee par un bloc qui ne peut rien montrer : KLGGALQAK chez s4, 1 050 requetes,
taux de base 0,934, gain 1,00. On rejoue donc tous les competiteurs au gain macro-moyenne par
bloc (pMHC x donneur, au moins 40 requetes), avec un bootstrap sur les requetes DANS chaque bloc.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
import distances as dm                                                     # noqa: E402
from evaluation import (masque_hors_famille_stricte, gain_macro, fusion_de_rangs,
                        echelle_locale)                                    # noqa: E402
from tour5_representation import dist_cdr3_alignement, sans_cdr3           # noqa: E402
from tour7_poids_structuraux import encode_tout                            # noqa: E402
BASE = ICI.parents[1]


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    Da, Db = matrice_paires(Ea, wa, D), matrice_paires(Eb, wb, D)
    D_ref = Da + Db

    ga = sans_cdr3(d, ix, D, "a"); gb = sans_cdr3(d, ix, D, "b")
    la = dist_cdr3_alignement(d.cdr3_a.tolist()); lb = dist_cdr3_alignement(d.cdr3_b.tolist())
    D_ali = ga + gb + 39.0 * (la + lb)

    prof = pd.read_csv(BASE / "profil_contacts.csv")
    freq = {(r.chaine, int(r.imgt)): r.frequence for r in prof.itertuples()}
    Ta, sa = encode_tout(d, "a", ix); Tb, sb = encode_tout(d, "b", ix)
    pa = np.array([freq.get(("A", p), 0.0) for p, _ in sa], dtype=np.float32)
    pb = np.array([freq.get(("B", p), 0.0) for p, _ in sb], dtype=np.float32)
    D_con = matrice_paires(Ta, pa, D) + matrice_paires(Tb, pb, D)

    cand = {
        "TCRdist (cadre IMGT)": D_ref,
        "CDR3 aligne": D_ali,
        "echelle locale": echelle_locale(D_ref),
        "CDR3 aligne + echelle locale": echelle_locale(D_ali),
        "poids de contact (complexes)": D_con,
        "contact + CDR3 aligne": matrice_paires(Ta, pa, D) + matrice_paires(Tb, pb, D)
                                 + 39.0 * (la + lb),
        "alpha seule": Da,
        "beta seule": Db,
    }
    lignes, detail = [], {}
    for nom, Dm in cand.items():
        g, lo, hi, par, *_ = gain_macro(Dm, pm, don, masque_paires=msk)
        lignes.append(dict(methode=nom, gain_macro=g, ic_bas=lo, ic_haut=hi))
        detail[nom] = par
        print(f"{nom:30s} gain macro {g:.4f} [{lo:.4f};{hi:.4f}]", flush=True)
    pd.DataFrame(lignes).to_csv(BASE / "tour10_gain_macro.csv", index=False)
    t = pd.DataFrame(detail)
    t.index.name = "bloc"
    t.round(3).to_csv(BASE / "tour10_par_bloc.csv")
    print("\ngain par bloc :")
    print(t.round(2).to_string())


if __name__ == "__main__":
    main()
