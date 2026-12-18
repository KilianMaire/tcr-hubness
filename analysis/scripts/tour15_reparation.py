"""Tour 15 : garder la correction de densite SANS casser l'agglomeration.

La mise a l'echelle locale gagne 30 pour cent en recuperation et perd en clusterisation parce
qu'elle rend la matrice non metrique. On essaie trois facons de la rendre agglomerable :
  1. passer par l'affinite puis revenir : d' = -log(exp(-d^2/(s_i s_j))) = d^2/(s_i s_j) ;
  2. rang symetrise, qui ne garde que l'ordre des voisinages ;
  3. distance de partage de voisins (SNN) : deux TCR sont proches s'ils partagent leurs voisins,
     ce qui est la correction de hub la plus utilisee en analyse de cellules uniques.
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.cluster import AgglomerativeClustering
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
from tour7_poids_structuraux import encode_tout                            # noqa: E402
from tour14_spectral import sigma                                          # noqa: E402
BASE = ICI.parents[1]


def snn(D, k=30):
    """Distance de partage de voisins : 1 moins l'indice de Jaccard des k plus proches voisins."""
    n = len(D)
    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    v = np.argsort(Dm, axis=1)[:, :k]
    A = np.zeros((n, n), dtype=np.float32)
    A[np.repeat(np.arange(n), k), v.ravel()] = 1.0
    inter = A @ A.T
    return (1.0 - inter / (2 * k - inter)).astype(np.float64)


def rang_sym(D):
    R = np.argsort(np.argsort(D, axis=1, kind="stable"), axis=1).astype(np.float64)
    return (R + R.T) / 2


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

    trans = {
        "brute": lambda S: S,
        "echelle locale (d^2/si sj)": lambda S: (S ** 2) / np.outer(sigma(S), sigma(S)),
        "rang symetrise": rang_sym,
        "voisins partages (SNN)": snn,
    }
    lignes = []
    for nomd, Dm in (("TCRdist", D_ref), ("contacts", D_con)):
        for g in np.unique(don):
            i = np.where(don == g)[0]; y = pm[i]
            if len(set(y)) < 2 or len(i) < 50:
                continue
            S0 = Dm[np.ix_(i, i)].astype(np.float64)
            S0 = (S0 + S0.T) / 2; np.fill_diagonal(S0, 0.0)
            for nomt, f in trans.items():
                S = f(S0); S = (S + S.T) / 2; np.fill_diagonal(S, 0.0)
                for mult in (2, 4, 8):
                    K = min(len(i) - 1, mult * len(set(y)))
                    lab = AgglomerativeClustering(n_clusters=K, metric="precomputed",
                                                  linkage="average").fit_predict(S)
                    lignes.append(dict(distance=nomd, transformation=nomt, K=f"{mult}x",
                                       donneur=g, n=len(i),
                                       ARI=adjusted_rand_score(y, lab),
                                       AMI=adjusted_mutual_info_score(y, lab)))
            print(f"  {nomd} / {g} fait", flush=True)
    t = pd.DataFrame(lignes); t.to_csv(BASE / "tour15_reparation.csv", index=False)
    r = (t.groupby(["distance", "transformation", "K"])
          .apply(lambda x: pd.Series({"ARI": np.average(x.ARI, weights=x.n),
                                      "AMI": np.average(x.AMI, weights=x.n)}))
          .reset_index().sort_values("ARI", ascending=False))
    print("\ntrie par ARI :")
    print(r.round(4).head(14).to_string(index=False))


if __name__ == "__main__":
    main()
