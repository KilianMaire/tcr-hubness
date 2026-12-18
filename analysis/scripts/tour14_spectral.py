"""Tour 14 : clusteriser correctement avec la mise a l'echelle locale.

Le tour 13 l'a appliquee a un lien moyen et l'ARI s'est effondre. C'est attendu : la mise a
l'echelle de Zelnik-Manor et Perona rend la matrice non metrique, ce qui casse l'agglomeration,
alors qu'elle a ete introduite POUR une affinite spectrale. On la remet donc a sa place.

Trois familles comparees, toutes DANS un donneur, contre le pMHC :
  - lien moyen sur la distance (la famille du tour 13, reference TCRdist comprise) ;
  - spectral sur l'affinite gaussienne a echelle locale exp(-d^2 / (s_i s_j)) ;
  - propagation d'etiquettes sur le graphe des k plus proches voisins mutuels.
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.cluster import AgglomerativeClustering, SpectralClustering
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
from tour7_poids_structuraux import encode_tout                            # noqa: E402
BASE = ICI.parents[1]


def sigma(D, k=20):
    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    return np.maximum(np.sort(Dm, axis=1)[:, k - 1], 1e-6)


def affinite_locale(D, k=20):
    s = sigma(D, k)
    A = np.exp(-(D ** 2) / np.outer(s, s))
    np.fill_diagonal(A, 1.0)
    return (A + A.T) / 2


def knn_mutuel(D, k=15):
    """Graphe des k plus proches voisins MUTUELS, puis composantes connexes.

    La mutualite est le point : elle coupe les liens qu'un hub impose a sens unique, ce qui est
    exactement ce que la mise a l'echelle locale corrige du cote de la distance.
    """
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    n = len(D)
    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    vois = np.argsort(Dm, axis=1)[:, :k]
    A = np.zeros((n, n), bool)
    A[np.repeat(np.arange(n), k), vois.ravel()] = True
    A = A & A.T
    return connected_components(csr_matrix(A), directed=False)[1]


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don = d.pmhc.values, d.donneur.values
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D_ref = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
    prof = pd.read_csv(BASE / "profil_contacts.csv")
    freq = {(r.chaine, int(r.imgt)): r.frequence for r in prof.itertuples()}
    Ta, sa = encode_tout(d, "a", ix); Tb, sb = encode_tout(d, "b", ix)
    pa = np.array([freq.get(("A", p), 0.0) for p, _ in sa], dtype=np.float32)
    pb = np.array([freq.get(("B", p), 0.0) for p, _ in sb], dtype=np.float32)
    D_con = matrice_paires(Ta, pa, D) + matrice_paires(Tb, pb, D)

    lignes = []
    for nomd, Dm in (("TCRdist", D_ref), ("contacts", D_con)):
        for g in np.unique(don):
            i = np.where(don == g)[0]
            y = pm[i]
            if len(set(y)) < 2 or len(i) < 50:
                continue
            S = Dm[np.ix_(i, i)].astype(np.float64)
            S = (S + S.T) / 2; np.fill_diagonal(S, 0.0)
            ne = len(set(y))
            for mult in (1, 2, 4):
                K = min(len(i) - 1, mult * ne)
                lab = AgglomerativeClustering(n_clusters=K, metric="precomputed",
                                              linkage="average").fit_predict(S)
                lignes.append(dict(distance=nomd, algo="lien moyen", K=f"{mult}x", donneur=g,
                                   n=len(i), ARI=adjusted_rand_score(y, lab),
                                   AMI=adjusted_mutual_info_score(y, lab)))
                A = affinite_locale(S)
                lab = SpectralClustering(n_clusters=K, affinity="precomputed",
                                         assign_labels="kmeans", random_state=0).fit_predict(A)
                lignes.append(dict(distance=nomd, algo="spectral echelle locale", K=f"{mult}x",
                                   donneur=g, n=len(i), ARI=adjusted_rand_score(y, lab),
                                   AMI=adjusted_mutual_info_score(y, lab)))
            for k in (5, 15, 30):
                lab = knn_mutuel(S, k)
                lignes.append(dict(distance=nomd, algo=f"kNN mutuel k={k}", K=f"{len(set(lab))}",
                                   donneur=g, n=len(i), ARI=adjusted_rand_score(y, lab),
                                   AMI=adjusted_mutual_info_score(y, lab)))
            print(f"  {nomd} / {g} fait", flush=True)

    t = pd.DataFrame(lignes)
    t.to_csv(BASE / "tour14_spectral.csv", index=False)
    r = (t.groupby(["distance", "algo", "K"])
          .apply(lambda x: pd.Series({"ARI": np.average(x.ARI, weights=x.n),
                                      "AMI": np.average(x.AMI, weights=x.n)}))
          .reset_index().sort_values("ARI", ascending=False))
    print("\nmoyenne ponderee par la taille du donneur, triee par ARI :")
    print(r.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
