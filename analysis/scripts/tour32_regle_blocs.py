"""Tour 32 : appliquer VRAIMENT la regle d'exclusion des blocs, et borner l'estimateur.

Le manuscrit annoncait qu'un bloc dont le taux de base depasse 0,90 etait ecarte « partout ». C'est
faux : le seuil n'existait que dans le script McPAS. Consequence, verifiee bloc par bloc :
  - dextrameres : KLGGALQAK chez s4, taux de base 0,9342, conserve ;
  - VDJdb : SIX blocs a taux de base exactement 1,0000, conserves, chacun epinglant le gain a 1,0 ;
  - VDJdb : un bloc (SLLMWITQV) a un taux de base NUL, qui ne survit que par le garde-fou
    max(base, 1e-9) de evaluation.py. Un seul succes dedans ferait exploser la moyenne macro de
    plusieurs ordres de grandeur : l'estimateur n'est pas borne.

On applique donc la regle telle qu'elle aurait du l'etre, sur les trois corpus, dans les deux sens :
un bloc n'est retenu que si 0 < taux de base <= 0,90. Un bloc saturé ne peut rien montrer ; un bloc
a taux nul ne peut rien mesurer. Les deux lectures sont publiees cote a cote.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                     # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
NBOOT = 4000


def analyse(nom, fichier, seuil_n=40):
    d = pd.read_csv(CORPUS / fichier)
    pm, don = d.pmhc.values, d.donneur.values
    msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
    _, v1 = precision_par_requete(echelle_locale(D, 20), pm, don, masque_paires=msk)
    base = np.empty(len(i0))
    for r, i in enumerate(i0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[i0], don[i0])])
    tous = {b: np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= seuil_n}
    gardes = {b: i for b, i in tous.items() if 0 < base[i].mean() <= 0.90}
    ecartes = [(b, base[i].mean(), len(i)) for b, i in tous.items() if b not in gardes]
    print(f"\n########## {nom} ##########")
    print(f"  blocs d'au moins {seuil_n} requetes : {len(tous)} ; retenus apres la regle "
          f"0 < taux de base <= 0,90 : {len(gardes)}")
    for b, ba, k in sorted(ecartes, key=lambda x: -x[1]):
        print(f"    ecarte : {b:36s} n={k:4d} taux de base {ba:.4f}")
    out = []
    for etiquette, bl in (("tous les blocs (lecture publiee)", tous),
                          ("regle appliquee", gardes)):
        b = list(bl.values())
        gm = lambda v, blocs: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                             for i in blocs]))
        g0, g1 = gm(v0, b), gm(v1, b)
        rng = np.random.default_rng(20260825)
        h = np.empty(NBOOT)
        for t in range(NBOOT):
            ch = rng.integers(0, len(b), len(b))
            tir = [b[c][rng.integers(0, len(b[c]), len(b[c]))] for c in ch]
            h[t] = gm(v1, tir) - gm(v0, tir)
        lo, hi = np.percentile(h, [2.5, 97.5])
        pos = sum(1 for i in b if v1[i].mean() > v0[i].mean())
        print(f"  {etiquette:34s} {len(b):3d} blocs  {g0:.4f} -> {g1:.4f}  delta {g1-g0:+.4f}  "
              f"IC blocs [{lo:+.4f} ; {hi:+.4f}]" + ("" if lo > 0 else ("  <-- IC entierement negatif" if hi < 0 else "  <-- contient zero"))
              + f"  ({pos}/{len(b)} blocs ameliores)", flush=True)
        out.append(dict(corpus=nom, lecture=etiquette, blocs=len(b), tcrdist=g0, echelle=g1,
                        delta=g1 - g0, bas=lo, haut=hi, blocs_ameliores=pos))
    return out


def main():
    o = analyse("dextrameres ITRAP", "corpus.csv")
    o += analyse("VDJdb", "corpus_vdjdb.csv")
    o += analyse("McPAS-TCR", "corpus_mcpas.csv", seuil_n=30)
    pd.DataFrame(o).to_csv(BASE / "tables" / "tour32_regle_blocs.csv", index=False)


if __name__ == "__main__":
    main()
