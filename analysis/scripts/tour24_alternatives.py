"""Tour 24 : la correction est-elle speciale, et le sigma de la requete sert-il a quelque chose ?

Trois questions, posees apres coup par une relecture adverse du manuscrit.

1. AU RANG, LE SIGMA DE LA REQUETE S'ANNULE. Pour une requete i fixee, s_i est constant sur
   toute la ligne, donc l'ordre induit par d(i,j)/sqrt(s_i s_j) est celui de d(i,j)/sqrt(s_j).
   La mise a l'echelle locale, EN RECUPERATION, n'est donc pas une correction symetrique : c'est
   une penalite cote candidat, qui defavorise un recepteur assis dans une region dense. On le
   verifie numeriquement plutot que de l'affirmer.

2. EST-CE PROPRE A CET ESTIMATEUR ? On rejoue deux autres reductions de hubness du catalogue de
   Feldbauer et Flexer : NICDM (moyenne des k plus proches au lieu du k-ieme) et la proximite
   mutuelle. Si l'effet est une propriete de l'espace, elles doivent marcher aussi. Note : le
   stage 60 du projet avait conclu que la proximite mutuelle etait INEVALUABLE ; sur ces corpus
   elle est evaluable et elle marche, ce qui leve cette dette.

3. LA MESURE MACRO EST-ELLE MANIPULABLE ? On ajoute un temoin sans aucune justification de
   hubness, l'echelle globale (division par la distance moyenne a tout le corpus). S'il obtient
   un gain macro comparable, alors le gain macro seul ne peut pas porter l'argument, et c'est
   l'AUC inductive du banc IMMREP22 qui doit le porter.
   AMENDE LE 26 AOUT 2026. Ce temoin etait annonce ici comme DEGENERE, sur la foi d'un calcul
   fautif corrige depuis (ERRATA.md, tour 36). Il ne l'est pas : il egale l'echelle locale sur
   le gain macro tout en laissant la structure de hub en place. La conclusion du point 3 est
   inchangee, et mieux etayee qu'elle ne l'etait.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import skew

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                     # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
K = 20
MIN_BLOC = 40
NBOOT = 4000


def occurrences(D, k=10):
    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    return np.bincount(np.argsort(Dm, axis=1)[:, :k].ravel(), minlength=len(D))


def sigma(D, k=K):
    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    return np.maximum(np.sort(Dm, axis=1)[:, k - 1], 1e-6)


def candidat_seul(D, k=K):
    """d(i,j) / sqrt(s_j) : la moitie candidat de l'echelle locale, sans le facteur de requete."""
    return D / np.sqrt(sigma(D, k))[None, :]


def nicdm(D, k=K):
    """Non-iterative contextual dissimilarity measure : moyenne des k plus proches."""
    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    mu = np.maximum(np.sort(Dm, axis=1)[:, :k].mean(axis=1), 1e-6)
    return D / np.sqrt(np.outer(mu, mu))


def proximite_mutuelle(D):
    """Proximite mutuelle, approximation par independance des rangs.

    MP(i,j) vaut la probabilite qu'un point tire au hasard soit a la fois plus loin de i que ne
    l'est j, et plus loin de j que ne l'est i. On l'estime par le produit des deux parts.
    """
    n = len(D)
    R = np.argsort(np.argsort(D, axis=1, kind="stable"), axis=1).astype(np.float32)
    Q = (n - 1 - R) / float(n - 1)
    return 1.0 - Q * Q.T


def echelle_globale(D):
    """TEMOIN : division par la distance moyenne a TOUT le corpus, pas au voisinage.

    La diagonale est retiree par soustraction. La version d'origine la mettait a np.inf avant
    de moyenner la ligne, ce qui rendait l'echelle infinie partout et la matrice identiquement
    nulle ; voir ERRATA.md et le tour 36. Ce temoin n'est PAS degenere une fois calcule
    correctement : il bat TCRdist, ce qui est le fait que le tour 36 exploite.
    """
    n = len(D)
    g = np.maximum((D.sum(axis=1) - np.diag(D)) / (n - 1), 1e-6)
    return D / np.sqrt(np.outer(g, g))


def analyse(nom, fichier):
    d = pd.read_csv(fichier)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D_ref = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)

    idx0, v0 = precision_par_requete(D_ref, pm, don, masque_paires=msk)
    base = np.empty(len(idx0))
    for r, i in enumerate(idx0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[idx0], don[idx0])])
    blocs = {b: np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= MIN_BLOC}
    gm = lambda v: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                  for i in blocs.values()]))
    rng = np.random.default_rng(20260825)
    tir = {b: rng.integers(0, len(i), (NBOOT, len(i))) for b, i in blocs.items()}

    def boot(v):
        return np.array([np.mean([v[i[tir[b][t]]].mean() / max(base[i[tir[b][t]]].mean(), 1e-9)
                                  for b, i in blocs.items()]) for t in range(NBOOT)])

    b0 = boot(v0); g0 = gm(v0)
    print(f"\n########## {nom} : {len(d)} clonotypes, {len(blocs)} blocs ##########")
    N0 = occurrences(D_ref)
    print(f"  {'TCRdist':30s} {g0:.4f}                              "
          f"asym {skew(N0):+.4f}  jamais tires {int((N0 == 0).sum())}")
    jeux = {"echelle locale k=20": echelle_locale(D_ref, K),
            "candidat seul d/sqrt(s_j)": candidat_seul(D_ref),
            "NICDM k=20": nicdm(D_ref),
            "proximite mutuelle": proximite_mutuelle(D_ref),
            "TEMOIN echelle globale": echelle_globale(D_ref)}
    out = [dict(corpus=nom, methode="TCRdist", gain=g0, delta=0.0, ic_bas=0.0, ic_haut=0.0,
                asymetrie=float(skew(N0)), jamais_tires=int((N0 == 0).sum()))]
    for nm, X in jeux.items():
        idx, v = precision_par_requete(X, pm, don, masque_paires=msk)
        assert (idx == idx0).all(), "les requetes retenues doivent etre les memes"
        dd = boot(v) - b0
        lo, hi = np.percentile(dd, [2.5, 97.5])
        N = occurrences(X)
        print(f"  {nm:30s} {gm(v):.4f} delta {gm(v)-g0:+.4f} [{lo:+.4f};{hi:+.4f}]  "
              f"asym {skew(N):+.4f}  jamais tires {int((N == 0).sum())}", flush=True)
        out.append(dict(corpus=nom, methode=nm, gain=gm(v), delta=gm(v) - g0, ic_bas=lo,
                        ic_haut=hi, asymetrie=float(skew(N)),
                        jamais_tires=int((N == 0).sum())))
    return out


def main():
    lignes = analyse("dextrameres ITRAP", CORPUS / "corpus.csv")
    lignes += analyse("VDJdb", CORPUS / "corpus_vdjdb.csv")
    pd.DataFrame(lignes).to_csv(BASE / "tables" / "tour24_alternatives.csv", index=False)
    print("\nLecture. Le candidat seul reproduit l'echelle locale au chiffre pres : au rang, le "
          "facteur de requete s'annule.\nDeux autres reductions de hubness gagnent aussi, donc "
          "l'effet est une propriete de l'espace et non de cet estimateur.\nLe temoin global, "
          "une seule valeur par recepteur et aucun voisin consulte, egale l'echelle locale sur "
          "le gain macro\nen laissant la structure de hub intacte : cette mesure ne separe donc "
          "pas les deux mecanismes, il faut lire l'AUC IMMREP22 avec.")


if __name__ == "__main__":
    main()
