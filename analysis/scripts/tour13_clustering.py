"""Tour 13 : ce que la demande visait vraiment, CLUSTERISER, et le test apparie de la meilleure
combinaison a deux ingredients.

Le tour 12 a montre deux choses qu'il faut prendre au serieux :
  - la meilleure combinaison n'est PAS celle du tour 11 : retirer l'alignement du CDR3 fait
    MIEUX (contacts + echelle locale). Le choix est fait apres coup, il est declare comme tel.
  - le gain est propre aux regimes ou la germline est neutralisee ; sur toutes les paires du
    meme donneur, la nouvelle distance PERD. Ce n'est pas cache, c'est mesure ici aussi.

Clusterisation : agglomeration par lien moyen DANS chaque donneur (le peptide et le donneur
sont confondus dans ce corpus, clusteriser entre donneurs noterait le donneur), balayage de K,
ARI et AMI contre le pMHC.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.cluster import AgglomerativeClustering
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
from evaluation import (masque_hors_famille_stricte, masque_hors_famille,
                        precision_par_requete, echelle_locale)             # noqa: E402
from tour5_representation import dist_cdr3_alignement, sans_cdr3           # noqa: E402
from tour7_poids_structuraux import encode_tout                            # noqa: E402
BASE = ICI.parents[1]
NBOOT = 4000


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D_ref = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
    la = dist_cdr3_alignement(d.cdr3_a.tolist()); lb = dist_cdr3_alignement(d.cdr3_b.tolist())
    prof = pd.read_csv(BASE / "profil_contacts.csv")
    freq = {(r.chaine, int(r.imgt)): r.frequence for r in prof.itertuples()}
    Ta, sa = encode_tout(d, "a", ix); Tb, sb = encode_tout(d, "b", ix)
    pa = np.array([freq.get(("A", p), 0.0) for p, _ in sa], dtype=np.float32)
    pb = np.array([freq.get(("B", p), 0.0) for p, _ in sb], dtype=np.float32)
    D_con = matrice_paires(Ta, pa, D) + matrice_paires(Tb, pb, D)
    jeux = {"TCRdist": D_ref,
            "contacts seuls": D_con,
            "echelle locale seule": echelle_locale(D_ref),
            "contacts + echelle locale": echelle_locale(D_con),
            "les trois (avec alignement)": echelle_locale(D_con + 39.0 * (la + lb))}

    # ---------- 1. test apparie de la combinaison a deux ingredients ----------
    for rn, msk in (("hors famille stricte", masque_hors_famille_stricte(va, vb)),
                    ("gene V different", masque_hors_famille(va, vb))):
        idx0, v0 = precision_par_requete(D_ref, pm, don, masque_paires=msk)
        base = np.empty(len(idx0))
        for r, i in enumerate(idx0):
            c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
            base[r] = (pm[c] == pm[i]).mean()
        cle = np.array([f"{a}|{b}" for a, b in zip(pm[idx0], don[idx0])])
        blocs = {b: np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= 40}
        rng = np.random.default_rng(20260825)
        tir = {b: rng.integers(0, len(i), (NBOOT, len(i))) for b, i in blocs.items()}

        def boot(v):
            o = np.empty(NBOOT)
            for t in range(NBOOT):
                o[t] = np.mean([v[i[tir[b][t]]].mean() / max(base[i[tir[b][t]]].mean(), 1e-9)
                                for b, i in blocs.items()])
            return o

        def gm(v):
            return float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                  for i in blocs.values()]))
        b0 = boot(v0)
        print(f"\n=== {rn} : gain macro P@10, teste contre TCRdist ({gm(v0):.4f}) ===")
        for nom, Dm in jeux.items():
            if nom == "TCRdist":
                continue
            _, v = precision_par_requete(Dm, pm, don, masque_paires=msk)
            diff = boot(v) - b0
            lo, hi = np.percentile(diff, [2.5, 97.5])
            print(f"  {nom:28s} {gm(v):.4f} delta {gm(v)-gm(v0):+.4f} [{lo:+.4f};{hi:+.4f}]"
                  + ("  <-- IC exclut zero" if lo > 0 else ""), flush=True)

    # ---------- 2. clusterisation ----------
    print("\n=== clusterisation par lien moyen, DANS chaque donneur, ARI/AMI contre le pMHC ===")
    lignes = []
    for nom, Dm in jeux.items():
        for mult in (1, 2, 4, 8, 16):
            aris, amis, poids = [], [], []
            for g in np.unique(don):
                i = np.where(don == g)[0]
                y = pm[i]
                if len(set(y)) < 2 or len(i) < 50:
                    continue
                K = min(len(i) - 1, mult * len(set(y)))
                S = Dm[np.ix_(i, i)].astype(np.float64)
                S = (S + S.T) / 2; np.fill_diagonal(S, 0.0)
                lab = AgglomerativeClustering(n_clusters=K, metric="precomputed",
                                              linkage="average").fit_predict(S)
                aris.append(adjusted_rand_score(y, lab))
                amis.append(adjusted_mutual_info_score(y, lab))
                poids.append(len(i))
            a = float(np.average(aris, weights=poids)); m_ = float(np.average(amis, weights=poids))
            lignes.append(dict(methode=nom, K_sur_nb_epitopes=mult, ARI=a, AMI=m_))
            print(f"  {nom:28s} K={mult}x  ARI={a:.4f}  AMI={m_:.4f}", flush=True)
    pd.DataFrame(lignes).to_csv(BASE / "tour13_clustering.csv", index=False)


if __name__ == "__main__":
    main()
