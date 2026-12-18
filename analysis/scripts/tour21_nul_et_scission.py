"""Tour 21 : le gain est-il un artefact de la MESURE, et tient-il sur des épitopes disjoints ?

Contrôle 1, le plus important qui restait. La mise à l'échelle locale change le classement des
voisins ; le gain macro divise une précision par un taux de base. Rien ne garantit a priori que
la combinaison des deux ne produise pas un gain apparent SANS aucun signal. On permute donc les
étiquettes pMHC A L'INTERIEUR de chaque donneur, en gardant la structure des blocs, et on
vérifie que le gain retombe à zéro des deux côtés.

Contrôle 2. Les 46 épitopes de VDJdb sont scindés en deux moitiés disjointes, et l'effet est
mesuré séparément sur chacune. Ce n'est pas une réplication indépendante, c'est une vérification
que l'effet n'est pas porté par une poignée d'épitopes.
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                    # noqa: E402
BASE = ICI.parents[1]


def gain_macro(D, pm, don, msk, mini=40):
    idx, v = precision_par_requete(D, pm, don, masque_paires=msk)
    if len(idx) == 0:
        return float("nan"), 0
    base = np.empty(len(idx))
    for r, i in enumerate(idx):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{c}" for a, c in zip(pm[idx], don[idx])])
    bl = [np.where(cle == x)[0] for x in np.unique(cle) if (cle == x).sum() >= mini]
    if not bl:
        return float("nan"), 0
    return float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9) for i in bl])), len(bl)


def charge(f):
    d = pd.read_csv(f)
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    return d, matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)


def nul(nom, f, n_perm=20):
    d, Dref = charge(f)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    Dloc = echelle_locale(Dref)
    g0, nb = gain_macro(Dref, pm, don, msk)
    g1, _ = gain_macro(Dloc, pm, don, msk)
    print(f"\n### {nom} — nul à étiquettes permutées dans le donneur, {n_perm} tirages")
    print(f"  OBSERVE : TCRdist {g0:.4f} -> echelle locale {g1:.4f}  delta {g1-g0:+.4f} "
          f"({nb} blocs)")
    rng = np.random.default_rng(20260825)
    d0, d1, dd = [], [], []
    for t in range(n_perm):
        p = pm.copy()
        for g in np.unique(don):
            i = np.where(don == g)[0]
            p[i] = rng.permutation(pm[i])
        a, _ = gain_macro(Dref, p, don, msk)
        b, _ = gain_macro(Dloc, p, don, msk)
        d0.append(a); d1.append(b); dd.append(b - a)
    d0, d1, dd = np.array(d0), np.array(d1), np.array(dd)
    print(f"  NUL     : TCRdist {d0.mean():.4f} +/- {d0.std():.4f} | "
          f"echelle locale {d1.mean():.4f} +/- {d1.std():.4f}")
    print(f"  NUL delta : {dd.mean():+.4f} +/- {dd.std():.4f} "
          f"(etendue {dd.min():+.4f} a {dd.max():+.4f})")
    z = (g1 - g0 - dd.mean()) / max(dd.std(), 1e-9)
    print(f"  le delta observe est a z = {z:+.1f} du nul", flush=True)


def scission(f, n=2):
    d, Dref = charge(f)
    Dloc = echelle_locale(Dref)
    eps = sorted(pd.unique(d.pmhc))
    rng = np.random.default_rng(20260825); rng.shuffle(eps)
    print(f"\n### VDJdb — scission en {n} moitiés d'épitopes disjointes ({len(eps)} épitopes)")
    for k in range(n):
        garde = set(eps[k::n])
        i = np.where(d.pmhc.isin(garde).values)[0]
        pm, don, va, vb = (d.pmhc.values[i], d.donneur.values[i],
                           d.va.values[i], d.vb.values[i])
        msk = masque_hors_famille_stricte(va, vb)
        g0, nb = gain_macro(Dref[np.ix_(i, i)], pm, don, msk)
        g1, _ = gain_macro(Dloc[np.ix_(i, i)], pm, don, msk)
        print(f"  moitié {k} : {len(i)} clonotypes, {len(garde)} épitopes, {nb} blocs | "
              f"{g0:.4f} -> {g1:.4f}  delta {g1-g0:+.4f}", flush=True)


if __name__ == "__main__":
    nul("dextrameres ITRAP", BASE / "corpus.csv")
    nul("VDJdb", BASE / "corpus_vdjdb.csv")
    scission(BASE / "corpus_vdjdb.csv")
