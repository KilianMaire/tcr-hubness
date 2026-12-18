"""Tour 41 : la clusterisation echoue-t-elle parce que la distance corrigee n'est pas une metrique ?

Protocole fige avant calcul dans analysis/PREENREGISTREMENT_tour41.md. EXPLORATOIRE.

Le tour 13 mesure la chute d'ARI sous echelle locale. Ce tour teste sa CAUSE, en reparant la
propriete metrique de deux facons et en relisant la meme clusterisation. Tout se fait dans chaque
donneur, comme au tour 13, ce qui rend les calculs exacts abordables.

DEFAUT DE CONCEPTION, constate au test a blanc et conserve tel quel. R_add ajoute une constante a
toutes les distances ; or le lien moyen est INVARIANT par decalage additif, puisque la moyenne
inter-clusters se decale d'autant et que l'ordre des fusions ne change pas. R_add ne peut donc rien
changer a la clusterisation, et les colonnes ARI/AMI de R_add sont necessairement celles de la
distance non reparee. On le publie quand meme : c'est la demonstration, par construction, qu'une
reparation metrique par constante ne peut pas expliquer l'ecart d'ARI sous lien moyen. Seule R_clo
teste reellement quelque chose.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.cluster import AgglomerativeClustering
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires      # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                       # noqa: E402
from tour38_plafond import compare                                            # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
EXACT_MAX = 1500          # au-dela, la mesure des triples est echantillonnee
N_TIRAGES = 10_000_000
GRAINE = 20260825
FACTEURS = (1, 2, 4, 8, 16)


def defaut_triangulaire(S):
    """max(d(i,j) - d(i,k) - d(k,j)) et proportion de triples violants, EXACT.

    min_k (d(i,k)+d(k,j)) est un produit min-plus ; on le fait par blocs de lignes pour tenir
    en memoire. La diagonale est exclue en mettant d(i,i) a +inf dans le terme intermediaire.
    """
    m = len(S)
    # float32 et blocs de 32 lignes : le tableau intermediaire est (bloc, k, j), soit 32 x m x m.
    A = S.astype(np.float32); np.fill_diagonal(A, np.inf)
    Sf = S.astype(np.float32)
    pire, viol, total = -np.inf, 0, 0
    for a in range(0, m, 32):
        b = min(a + 32, m)
        # k == i et k == j sont deja exclus : A a une diagonale infinie des deux cotes.
        mini = (A[a:b, :, None] + A[None, :, :]).min(axis=1)
        ecart = Sf[a:b] - mini
        np.fill_diagonal(ecart[:, a:b], -np.inf)
        pire = max(pire, float(ecart.max()))
        viol += int((ecart > 1e-9).sum()); total += (b - a) * m - (b - a)
    return max(pire, 0.0), viol / max(total, 1)


def defaut_echantillonne(S, n=N_TIRAGES):
    m = len(S)
    rng = np.random.default_rng(GRAINE)
    i, j, k = (rng.integers(0, m, n) for _ in range(3))
    ok = (i != j) & (j != k) & (i != k)
    i, j, k = i[ok], j[ok], k[ok]
    e = S[i, j] - S[i, k] - S[k, j]
    return max(float(e.max()), 0.0), float((e > 1e-9).mean())


def fermeture(S):
    """Fermeture metrique par Floyd-Warshall, vectorise sur les colonnes."""
    D = S.copy()
    for k in range(len(D)):
        np.minimum(D, D[:, k][:, None] + D[k][None, :], out=D)
    return D


def par_donneur(D, don, fn):
    """Applique fn a la sous-matrice de chaque donneur, et recolle dans une matrice pleine.

    Les paires inter-donneurs sont laissees telles quelles : la clusterisation du tour 13 ne les
    consulte jamais, et la propriete metrique n'est revendiquee que par donneur.
    """
    out = D.copy()
    for g in np.unique(don):
        ix = np.where(don == g)[0]
        out[np.ix_(ix, ix)] = fn(D[np.ix_(ix, ix)])
    return out


def clusterise(D, pm, don):
    """ARI et AMI par lien moyen dans chaque donneur, moyennes ponderees par l'effectif."""
    res = {}
    for f in FACTEURS:
        ari, ami, poids = [], [], []
        for g in np.unique(don):
            ix = np.where(don == g)[0]
            if len(ix) < 6:
                continue
            y = pm[ix]
            K = max(2, min(len(ix) - 1, f * len(np.unique(y))))
            S = D[np.ix_(ix, ix)].copy()
            S = (S + S.T) / 2.0; np.fill_diagonal(S, 0.0)
            lab = AgglomerativeClustering(n_clusters=K, metric="precomputed",
                                          linkage="average").fit_predict(S)
            ari.append(adjusted_rand_score(y, lab)); ami.append(adjusted_mutual_info_score(y, lab))
            poids.append(len(ix))
        p = np.array(poids, float); p /= p.sum()
        res[f] = (float(np.dot(p, ari)), float(np.dot(p, ami)))
    return res


def analyse(nom, fichier, seuil_n=40):
    d = pd.read_csv(CORPUS / fichier)
    pm, don = d.pmhc.values, d.donneur.values
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    E = echelle_locale(D, 20)
    print(f"\n########## {nom} : {len(d)} recepteurs, {len(np.unique(don))} donneurs ##########",
          flush=True)

    print("  [A] defaut triangulaire, par donneur", flush=True)
    cs = {}
    for etiquette, S in (("TCRdist", D), ("echelle locale k=20", E)):
        pires, taux, n_exact, n_ech = [], [], 0, 0
        for g in np.unique(don):
            i = np.where(don == g)[0]
            if len(i) < 3:
                continue
            sub = S[np.ix_(i, i)]
            if len(i) <= EXACT_MAX:
                p, tx = defaut_triangulaire(sub); n_exact += 1
            else:
                p, tx = defaut_echantillonne(sub); n_ech += 1
            pires.append(p); taux.append(tx)
        cs[etiquette] = max(pires)
        print(f"      {etiquette:22s} violation max {max(pires):.6f} ; triples violants "
              f"{100*np.mean(taux):.3f} % en moyenne par donneur  "
              f"({n_exact} donneurs exacts, {n_ech} echantillonnes)", flush=True)

    print("  [B] reparations et relecture", flush=True)
    c = cs["echelle locale k=20"]
    lectures = [("TCRdist", D), ("echelle locale k=20", E),
                ("R_add constante +%.4f" % c, par_donneur(E, don, lambda S, c=c: S + c)),
                ("R_clo fermeture metrique", par_donneur(E, don, fermeture))]
    msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
    i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
    out = []
    for etiquette, S in lectures:
        cl = clusterise(S, pm, don)
        ic, vc = precision_par_requete(S, pm, don, masque_paires=msk)
        r = compare(i0, v0, ic, vc, pm, don, msk, seuil_n, avec_ic=False)
        g = f"{r['delta']:+.4f}" if r else "n/a"
        print(f"      {etiquette:28s} gain macro {g}  " +
              "  ".join(f"K={f}x ARI={cl[f][0]:.4f} AMI={cl[f][1]:.4f}" for f in FACTEURS),
              flush=True)
        for f in FACTEURS:
            out.append(dict(corpus=nom, lecture=etiquette, K=f, ARI=cl[f][0], AMI=cl[f][1],
                            gain_delta=(r["delta"] if r else float("nan")),
                            violation_max=cs.get(etiquette, float("nan"))))
    return out


def main():
    o = analyse("dextrameres ITRAP", "corpus.csv")
    o += analyse("VDJdb", "corpus_vdjdb.csv")
    o += analyse("McPAS-TCR", "corpus_mcpas.csv", seuil_n=30)
    t = pd.DataFrame(o)
    t.to_csv(BASE / "tables" / "tour41_metrique.csv", index=False)
    print("\n=== regle pre-enregistree : une reparation reduit la limitation 7 si elle atteint "
          "l'ARI de TCRdist au K ou TCRdist culmine, sur dextrameres ET VDJdb ===")
    for nom in ("dextrameres ITRAP", "VDJdb"):
        s = t[t.corpus == nom]
        ref = s[s.lecture == "TCRdist"]
        kmax = int(ref.loc[ref.ARI.idxmax(), "K"]); cible = ref.ARI.max()
        print(f"  {nom}: TCRdist culmine a K={kmax}x, ARI={cible:.4f}")
        for lec in s.lecture.unique():
            if lec == "TCRdist":
                continue
            a = float(s[(s.lecture == lec) & (s.K == kmax)].ARI.iloc[0])
            print(f"      {lec:28s} ARI={a:.4f}  {'ATTEINT' if a >= cible else 'en dessous'}")


if __name__ == "__main__":
    main()
