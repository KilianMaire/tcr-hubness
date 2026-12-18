"""Tour 18 : d'ou vient le gain de la mise a l'echelle locale, et jusqu'ou tient-il ?

Ce que ce tour doit etablir, sur les DEUX corpus :
  1. le gain tient-il a toutes les profondeurs de recuperation, et pour tout reglage k ?
  2. la structure de HUB existe-t-elle vraiment ici, et la correction la reduit-elle ? On mesure
     l'asymetrie du nombre d'occurrences N_k (combien de fois un TCR est tire dans les k plus
     proches voisins des autres) avant et apres.
  3. le gain porte-t-il aussi la clusterisation, ou seulement la recuperation ?

Rappel utile : le stage 60 du projet avait teste la HUBNESS sur un autre corpus et conclu que
l'hypothese ne tenait pas, la correction pre-enregistree (mutual proximity) etant par ailleurs
INEVALUABLE parce que son estimateur saturait. Ici la correction est differente et evaluable.
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import skew
from sklearn.cluster import AgglomerativeClustering
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                    # noqa: E402
BASE = ICI.parents[1]


def occurrences(D, k=10):
    """N_k : combien de fois chaque point est tire dans les k plus proches voisins des autres."""
    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    v = np.argsort(Dm, axis=1)[:, :k]
    return np.bincount(v.ravel(), minlength=len(D))


def gain(D, pm, don, msk, base, blocs, k=10):
    """Les blocs dependent de k : une requete n'entre que si elle a au moins k candidats."""
    idx, v = precision_par_requete(D, pm, don, k=k, masque_paires=msk)
    b, bl = base[k], blocs[k]
    return float(np.mean([v[i].mean() / max(b[i].mean(), 1e-9) for i in bl.values()]))


def analyse(nom, f):
    d = pd.read_csv(f)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D_ref = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
    print(f"\n########## {nom} : {len(d)} clonotypes, {d.pmhc.nunique()} etiquettes ##########")

    # blocs et taux de base, une fois par profondeur
    base, blocs = {}, {}
    for k in (1, 5, 10, 25, 50):
        idx, _ = precision_par_requete(D_ref, pm, don, k=k, masque_paires=msk)
        b = np.empty(len(idx))
        for r, i in enumerate(idx):
            c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
            b[r] = (pm[c] == pm[i]).mean()
        base[k] = b
        cle = np.array([f"{a}|{c}" for a, c in zip(pm[idx], don[idx])])
        blocs[k] = {x: np.where(cle == x)[0] for x in np.unique(cle) if (cle == x).sum() >= 40}
    print("blocs retenus par profondeur : "
          + ", ".join(f"P@{k} {len(v)}" for k, v in blocs.items()))

    print("  gain macro par profondeur (TCRdist -> echelle locale k=20) :")
    D_loc = echelle_locale(D_ref)
    for k in (1, 5, 10, 25, 50):
        a = gain(D_ref, pm, don, msk, base, blocs, k)
        b_ = gain(D_loc, pm, don, msk, base, blocs, k)
        print(f"    P@{k:<3} {a:.4f} -> {b_:.4f}  ({100*(b_-a)/a:+.1f} %)", flush=True)

    print("  sensibilite au reglage k de l'echelle (gain macro P@10) :")
    for kk in (5, 10, 20, 40, 80, 160):
        print(f"    k={kk:<4} {gain(echelle_locale(D_ref, k=kk), pm, don, msk, base, blocs):.4f}",
              flush=True)

    print("  structure de hub, N_10 (asymetrie, maximum, jamais tires) :")
    for n_, X in (("TCRdist", D_ref), ("echelle locale", D_loc)):
        N = occurrences(X, 10)
        print(f"    {n_:16s} asymetrie {skew(N):+.4f}  N_max {N.max()}  "
              f"jamais tires {int((N == 0).sum())} sur {len(N)}")

    print("  clusterisation (lien moyen dans chaque bloc de donneur/allele, K = 4x) :")
    for n_, X in (("TCRdist", D_ref), ("echelle locale", D_loc)):
        A, Mi, P = [], [], []
        for g in np.unique(don):
            i = np.where(don == g)[0]; y = pm[i]
            if len(set(y)) < 2 or len(i) < 50:
                continue
            S = X[np.ix_(i, i)].astype(np.float64); S = (S + S.T) / 2
            np.fill_diagonal(S, 0.0)
            lab = AgglomerativeClustering(n_clusters=min(len(i) - 1, 4 * len(set(y))),
                                          metric="precomputed",
                                          linkage="average").fit_predict(S)
            A.append(adjusted_rand_score(y, lab)); Mi.append(adjusted_mutual_info_score(y, lab))
            P.append(len(i))
        print(f"    {n_:16s} ARI {np.average(A, weights=P):.4f}  "
              f"AMI {np.average(Mi, weights=P):.4f}")


if __name__ == "__main__":
    analyse("dextrameres ITRAP", BASE / "corpus.csv")
    analyse("VDJdb", BASE / "corpus_vdjdb.csv")
