"""Tour 5 : la pondaration n'etant pas la faiblesse de TCRdist, on attaque la REPRESENTATION.

Quatre leviers, tous sans GPU, tous notes contre TCRdist sur les MEMES requetes avec un
bootstrap apparie :

  1. alignement du CDR3 (Levenshtein normalise) au lieu du cadre IMGT rigide. Le cadre paie une
     penalite pleine des que les longueurs different ; un alignement absorbe l'insertion.
  2. mise a l'echelle locale : diviser par la densite du voisinage, contre l'effet de hub.
  3. fusion de rangs alpha / beta au lieu de la somme des distances.
  4. les trois combines.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires, REGIONS  # noqa: E402
import distances as dm                                                             # noqa: E402
from evaluation import (precision_at_k, masque_hors_famille_stricte, fusion_de_rangs,
                        precision_par_requete, bootstrap_apparie, echelle_locale)  # noqa: E402
BASE = ICI.parents[1]


def dist_cdr3_alignement(cdr3):
    """Levenshtein normalise par la longueur du plus long, sur les CDR3 bruts."""
    import numpy as np
    from rapidfuzz.distance import Levenshtein
    from rapidfuzz import process
    M = process.cdist(cdr3, cdr3, scorer=Levenshtein.normalized_distance,
                      dtype=np.float32, workers=-1)
    return M


def sans_cdr3(d, ix, D, chaine):
    sauve = dict(dm.REGIONS)
    dm.REGIONS.pop("CDR3")
    E, w, _ = dm.encode(d, f"seq_{chaine}", f"slots_{chaine}", ix)
    dm.REGIONS.clear(); dm.REGIONS.update(sauve)
    return matrice_paires(E, w, D)


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)

    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    Da = matrice_paires(Ea, wa, D); Db = matrice_paires(Eb, wb, D)
    D_ref = Da + Db
    print("reference construite", flush=True)

    # 1. CDR3 par alignement, boucles germinales inchangees
    ga = sans_cdr3(d, ix, D, "a"); gb = sans_cdr3(d, ix, D, "b")
    la = dist_cdr3_alignement(d.cdr3_a.tolist()); lb = dist_cdr3_alignement(d.cdr3_b.tolist())
    # meme budget que TCRdist : le CDR3 pese trois fois, sur une echelle comparable
    ech = (matrice_paires(Ea, wa, D).mean() + 1e-9)
    D_ali = ga + gb + 3.0 * 13 * (la + lb)
    print("alignement construit", flush=True)

    cand = {
        "TCRdist (cadre IMGT)": D_ref,
        "1. CDR3 aligne": D_ali,
        "2. echelle locale": echelle_locale(D_ref),
        "3. fusion rangs alpha/beta": fusion_de_rangs([Da, Db]),
        "4. aligne + echelle locale": echelle_locale(D_ali),
        "5. aligne + fusion + echelle": echelle_locale(fusion_de_rangs([ga + 39 * la,
                                                                       gb + 39 * lb])),
    }
    i_ref, v_ref = precision_par_requete(D_ref, pm, don, masque_paires=msk)
    lignes = []
    for nom, Dm_ in cand.items():
        i_t, v_t = precision_par_requete(Dm_, pm, don, masque_paires=msk)
        assert (i_t == i_ref).all()
        m, lo, hi = bootstrap_apparie(v_ref, v_t)
        r = precision_at_k(Dm_, pm, don, masque_paires=msk)
        lignes.append(dict(methode=nom, **{k: r[k] for k in ("P@1", "P@10", "P@25",
                                                             "taux_de_base", "n_requetes")},
                           delta_P10=m, ic_bas=lo, ic_haut=hi))
        etoile = "  <-- IC exclut zero" if (lo > 0 or hi < 0) else ""
        print(f"{nom:28s} P@1={r['P@1']:.4f} P@10={r['P@10']:.4f} "
              f"delta={m:+.4f} [{lo:+.4f};{hi:+.4f}]{etoile}", flush=True)
    pd.DataFrame(lignes).to_csv(BASE / "tour5_representation.csv", index=False)


if __name__ == "__main__":
    main()
