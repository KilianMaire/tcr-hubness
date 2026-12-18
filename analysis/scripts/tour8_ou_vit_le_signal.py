"""Tour 8 : diagnostic. Dans le regime hors famille STRICTE, quelle partie du recepteur porte
la recuperation du pMHC ?

Trois echecs de suite (poids appris, poids appris par position, poids issus des complexes)
disent qu'on ajoute des idees sans savoir ce qu'on essaie d'ameliorer. On note donc chaque bloc
SEUL : quatre boucles fois deux chaines, plus quelques recoupements. Le bloc qui porte le signal
designera ou une representation structurale aurait une chance de servir.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, matrice_paires, REGIONS  # noqa: E402
import distances as dm                                                     # noqa: E402
from evaluation import (precision_at_k, masque_hors_famille_stricte,
                        precision_par_requete, bootstrap_apparie)          # noqa: E402
BASE = ICI.parents[1]


def bloc(d, ix, D, regions, chaines):
    sauve = dict(dm.REGIONS)
    dm.REGIONS.clear()
    dm.REGIONS.update({r: sauve[r] for r in regions})
    Dm = None
    for c in chaines:
        E, w, _ = dm.encode(d, f"seq_{c}", f"slots_{c}", ix)
        M = matrice_paires(E, w, D)
        Dm = M if Dm is None else Dm + M
    dm.REGIONS.clear(); dm.REGIONS.update(sauve)
    return Dm


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    tout = list(REGIONS)
    germ = ["CDR1", "CDR2", "CDR2.5"]

    jeux = {
        "TOUT (= TCRdist)": (tout, "ab"),
        "CDR3 seul, deux chaines": (["CDR3"], "ab"),
        "germinal seul (CDR1+2+2.5)": (germ, "ab"),
        "CDR3 alpha seul": (["CDR3"], "a"),
        "CDR3 beta seul": (["CDR3"], "b"),
        "germinal alpha seul": (germ, "a"),
        "germinal beta seul": (germ, "b"),
        "TOUT alpha seul": (tout, "a"),
        "TOUT beta seul": (tout, "b"),
    }
    D_ref = bloc(d, ix, D, tout, "ab")
    i_ref, v_ref = precision_par_requete(D_ref, pm, don, masque_paires=msk)
    lignes = []
    for nom, (rg, ch) in jeux.items():
        Dm = bloc(d, ix, D, rg, ch)
        r = precision_at_k(Dm, pm, don, masque_paires=msk)
        _, v_t = precision_par_requete(Dm, pm, don, masque_paires=msk)
        m, lo, hi = bootstrap_apparie(v_ref, v_t)
        lignes.append(dict(methode=nom, **{k: r[k] for k in
                      ("P@1", "P@10", "P@25", "taux_de_base")},
                      delta_P10=m, ic_bas=lo, ic_haut=hi))
        print(f"{nom:28s} P@1={r['P@1']:.4f} P@10={r['P@10']:.4f} "
              f"gain@10={r['gain@10']:.2f} delta={m:+.4f} [{lo:+.4f};{hi:+.4f}]", flush=True)

    # Le signal vient-il d'une poignee de pMHC ?
    print("\nrecuperation par pMHC (TCRdist, regime strict, pMHC d'au moins 40 clonotypes) :")
    idx, v = precision_par_requete(D_ref, pm, don, masque_paires=msk)
    t = pd.DataFrame(dict(pmhc=pm[idx], don=don[idx], p10=v))
    g = t.groupby("pmhc").agg(n=("p10", "size"), p10=("p10", "mean"))
    b = pd.Series(pm).value_counts()
    g["part_du_corpus"] = (g.index.map(b) / len(d)).round(4)
    g = g[g.n >= 40].sort_values("p10", ascending=False)
    print(g.to_string())
    pd.DataFrame(lignes).to_csv(BASE / "tour8_blocs.csv", index=False)
    g.to_csv(BASE / "tour8_par_pmhc.csv")


if __name__ == "__main__":
    main()
