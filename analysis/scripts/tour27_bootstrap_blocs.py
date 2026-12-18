"""Tour 27 : rééchantillonner les BLOCS, et non seulement les requêtes.

Objection éditoriale, juste. La quantité rapportée est une moyenne sur dix blocs (sept pour
McPAS). Le bootstrap des tours 17, 22 et 24 rééchantillonne les requêtes A L'INTERIEUR de blocs
fixes : ses intervalles sont donc CONDITIONNELS au jeu de blocs observé et ignorent la source de
variance dominante, le tirage des blocs eux-mêmes. On ajoute ici un bootstrap hiérarchique, blocs
tirés avec remise puis requêtes tirées avec remise à l'intérieur des blocs tirés, et on publie les
deux intervalles côte à côte.

Second point, de protocole : le seuil de taille de bloc vaut 40 partout sauf sur McPAS, où le
tour 22 le fixe à 30 sans que le manuscrit le déclare. On rejoue donc McPAS à 40 aussi.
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


def prepare(f):
    d = pd.read_csv(f)
    pm, don = d.pmhc.values, d.donneur.values
    msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    idx0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
    _, v1 = precision_par_requete(echelle_locale(D, 20), pm, don, masque_paires=msk)
    base = np.empty(len(idx0))
    for r, i in enumerate(idx0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[idx0], don[idx0])])
    return cle, base, v0, v1


def intervalles(cle, base, v0, v1, seuil, graine=20260825):
    bl = [np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= seuil]
    gm = lambda v, blocs: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9) for i in blocs]))
    d_obs = gm(v1, bl) - gm(v0, bl)
    rng = np.random.default_rng(graine)

    # 1. requetes seules, blocs fixes (le bootstrap publie jusqu'ici)
    a = np.empty(NBOOT)
    for t in range(NBOOT):
        tir = [i[rng.integers(0, len(i), len(i))] for i in bl]
        a[t] = gm(v1, tir) - gm(v0, tir)
    lo_r, hi_r = np.percentile(a, [2.5, 97.5])

    # 2. hierarchique : blocs tires avec remise, puis requetes a l'interieur
    rng = np.random.default_rng(graine)
    b = np.empty(NBOOT)
    for t in range(NBOOT):
        ch = rng.integers(0, len(bl), len(bl))
        tir = [bl[c][rng.integers(0, len(bl[c]), len(bl[c]))] for c in ch]
        b[t] = gm(v1, tir) - gm(v0, tir)
    lo_b, hi_b = np.percentile(b, [2.5, 97.5])
    return len(bl), gm(v0, bl), gm(v1, bl), d_obs, lo_r, hi_r, lo_b, hi_b


def main():
    jeux = [("dextrameres ITRAP", "corpus.csv", 40),
            ("VDJdb", "corpus_vdjdb.csv", 40),
            ("McPAS-TCR", "corpus_mcpas.csv", 30),
            ("McPAS-TCR, seuil 40", "corpus_mcpas.csv", 40)]
    out = []
    cache = {}
    for nom, f, seuil in jeux:
        if f not in cache:
            cache[f] = prepare(CORPUS / f)
        n, g0, g1, d, lr, hr, lb, hb = intervalles(*cache[f], seuil)
        print(f"{nom:24s} seuil {seuil}  {n} blocs  {g0:.4f} -> {g1:.4f}  delta {d:+.4f}")
        print(f"{'':24s}   requetes seules [{lr:+.4f} ; {hr:+.4f}]"
              f"   hierarchique [{lb:+.4f} ; {hb:+.4f}]"
              + ("" if lb > 0 else "   <-- l'IC hierarchique CONTIENT zero"), flush=True)
        out.append(dict(corpus=nom, seuil=seuil, blocs=n, tcrdist=g0, echelle=g1, delta=d,
                        req_bas=lr, req_haut=hr, hier_bas=lb, hier_haut=hb))
    pd.DataFrame(out).to_csv(BASE / "tables" / "tour27_bootstrap_blocs.csv", index=False)


if __name__ == "__main__":
    main()
