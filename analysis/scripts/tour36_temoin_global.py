"""Tour 36 : le temoin adverse du tour 24 ne mesure pas ce qu'il annonce, et son remplacant
change la lecture.

CE QUI L'A DECLENCHE. Une sonde exploratoire cherchait si l'echelle locale se ramene a une
quantite calculable SANS voisins, a partir des seules marginales par position. La distance
etant additive sur les emplacements, l'esperance de d(x,Y) pour Y quelconque a une forme close.
Cette forme close a rendu un gain de 1,5562 sur ITRAP, la ou le temoin degenere du tour 24,
qui est cense mesurer la meme chose, rendait 0,8211. Deux quantites qui devraient coincider
n'avaient pas le meme comportement, ce qui laissait exactement deux possibilites.

LE DEFAUT. `tour24_alternatives.echelle_globale` calculait

    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    g = np.maximum(Dm.mean(axis=1), 1e-6)

La moyenne d'une ligne contenant un np.inf vaut np.inf. L'echelle valait donc l'infini pour
TOUS les recepteurs, et la matrice rendue etait identiquement nulle : zero valeur non nulle sur
104 325 796. Le classement obtenu n'etait pas un classement mais l'ordre des lignes du fichier,
que `np.argsort(kind="stable")` rend sur des ex aequo. Dans corpus_vdjdb.csv, 99,6 pour cent des
lignes consecutives partagent le pMHC. D'ou le +2,2028 : il mesure le tri du fichier.

CE QUE CE TOUR ETABLIT, dans l'ordre.

  1. Le temoin publie est bit a bit celui d'une matrice de zeros, sur les deux corpus.
  2. Les resultats PUBLIES ne sont pas touches. Remelanger les lignes du corpus, ce qui ne change
     aucune distance ni aucune etiquette et ne deplace que le depart des ex aequo, laisse le gain
     brut et le gain de l'echelle locale a la troisieme decimale (biais <= 0,0020 sur cinq
     tirages). Les ex aequo partiels se diluent ; seule la degenerescence TOTALE les fait parler.
  3. Le temoin CORRIGE n'est pas degenere : c'est un concurrent. Une echelle GLOBALE, un seul
     nombre par recepteur, aucun voisin consulte, bat TCRdist avec un intervalle excluant zero
     sur ITRAP et sur VDJdb.
  4. Et l'echelle LOCALE ne bat PAS ce concurrent sur le gain macro : l'intervalle apparie
     contient zero sur les TROIS corpus.
  5. Ce qui les separe n'est pas le gain mais la structure de hub. L'echelle locale la defait
     (asymetrie +1,26 -> +0,25), l'echelle globale la laisse en place (+1,26 -> +1,07).

LECTURE. La conclusion que le tour 24 avait tiree de son temoin, « le gain macro ne peut pas
porter l'argument », est JUSTE. Sa preuve etait vide. Elle en a maintenant une, et une meilleure :
non pas qu'une echelle absurde obtient un score absurde, mais qu'une echelle PARFAITEMENT
RAISONNABLE et sans aucune justification de hubness egale l'echelle locale sur cette mesure tout
en laissant les hubs intacts. Le gain macro ne distingue donc pas les deux mecanismes, et
l'argument repose bien sur l'AUC inductive d'IMMREP22 et sur la chute de la structure de hub.

Tour exploratoire, sans pre-enregistrement.
"""
import sys, warnings
from pathlib import Path

import numpy as np, pandas as pd
from scipy.stats import skew

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires      # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                       # noqa: E402
from tour24_alternatives import echelle_globale, nicdm, occurrences            # noqa: E402


def echelle_globale_fautive(D):
    """La version d'origine, conservee ICI et nulle part ailleurs, pour que la preuve du
    defaut reste executable apres sa correction dans le tour 24."""
    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    g = np.maximum(Dm.mean(axis=1), 1e-6)
    return D / np.sqrt(np.outer(g, g))

BASE = ICI.parents[1]
CORPUS = Path(__import__("os").environ.get(
    "CORPUS_DIR", "/Users/fzd181/tablo-tcr-structural/analysis/decouverte_3di_tcrdist"))
NBOOT = 4000
CORPORA = [("ITRAP", "corpus.csv"), ("VDJdb", "corpus_vdjdb.csv"), ("McPAS", "corpus_mcpas.csv")]


def structure_de_hub(D):
    """Asymetrie du comptage d'occurrences dans les dix plus proches, et nombre jamais tires.

    On importe `occurrences` du tour 24 plutot que de la reecrire : sa convention de tri
    departage les ex aequo autrement qu'un tri stable, et une reecriture deplacait l'asymetrie
    a la deuxieme decimale.
    """
    N = occurrences(D)
    return float(skew(N)), int((N == 0).sum())


def charge(fichier):
    d = pd.read_csv(CORPUS / fichier)
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    return d, matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)


def blocs_et_base(D, pm, don, msk):
    i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
    base = np.empty(len(i0))
    for r, i in enumerate(i0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[i0], don[i0])])
    bl = [np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= 40]
    return v0, base, bl


def preuve_du_defaut(D, pm, don, msk, v0, base, bl, gm):
    """Point 1 : le temoin publie rend-il exactement le gain d'une matrice de zeros ?"""
    G = echelle_globale_fautive(D)
    _, vG = precision_par_requete(G, pm, don, masque_paires=msk)
    _, vZ = precision_par_requete(np.zeros_like(D), pm, don, masque_paires=msk)
    return (int(np.count_nonzero(G)), G.size, gm(vG, bl), gm(vZ, bl),
            float(np.mean(pm[:-1] == pm[1:])))


def main():
    lignes = []
    for nom, fichier in CORPORA:
        d, D = charge(fichier)
        pm, don = d.pmhc.values, d.donneur.values
        msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
        v0, base, bl = blocs_et_base(D, pm, don, msk)
        gm = lambda v, blocs: float(np.mean(
            [v[i].mean() / max(base[i].mean(), 1e-9) for i in blocs]))

        print(f"\n{'='*78}\n{nom} : {len(d)} recepteurs, {len(bl)} blocs")
        nz, taille, g_temoin, g_zeros, adj = preuve_du_defaut(D, pm, don, msk, v0, base, bl, gm)
        print(f"  DEFAUT : valeurs non nulles rendues par echelle_globale {nz} / {taille} ; "
              f"gain du temoin {g_temoin:.4f} contre gain d'une matrice de zeros {g_zeros:.4f} ; "
              f"lignes consecutives de meme pMHC {adj:.1%}")

        mats = {"TCRdist": D,
                "echelle locale k=20": echelle_locale(D, k=20),
                "echelle GLOBALE corrigee": echelle_globale(D),
                "NICDM k=20": nicdm(D),
                "TEMOIN tel que publie": echelle_globale_fautive(D)}
        vs = {}
        for cle, mat in mats.items():
            _, v = precision_par_requete(mat, pm, don, masque_paires=msk)
            vs[cle] = v
            a, orph = structure_de_hub(mat)
            print(f"  {cle:26s} gain {gm(v, bl):.4f}  asymetrie {a:+7.4f}  jamais tires {orph:5d}")
            lignes.append(dict(corpus=nom, methode=cle, gain=gm(v, bl), asymetrie=a,
                               jamais_tires=orph))

        rng = np.random.default_rng(20260826)
        h_gb, h_lg = np.empty(NBOOT), np.empty(NBOOT)
        for t in range(NBOOT):
            ch = rng.integers(0, len(bl), len(bl))
            tir = [bl[c][rng.integers(0, len(bl[c]), len(bl[c]))] for c in ch]
            h_gb[t] = gm(vs["echelle GLOBALE corrigee"], tir) - gm(v0, tir)
            h_lg[t] = gm(vs["echelle locale k=20"], tir) - gm(vs["echelle GLOBALE corrigee"], tir)
        for nm, h, obs in [("globale corrigee moins TCRdist", h_gb,
                            gm(vs["echelle GLOBALE corrigee"], bl) - gm(v0, bl)),
                           ("LOCALE moins globale corrigee", h_lg,
                            gm(vs["echelle locale k=20"], bl)
                            - gm(vs["echelle GLOBALE corrigee"], bl))]:
            b, hh = np.percentile(h, [2.5, 97.5])
            print(f"  {nm:32s} {obs:+.4f} [{b:+.4f} ; {hh:+.4f}]"
                  f"  {'exclut zero' if b > 0 else 'CONTIENT ZERO'}")
            lignes.append(dict(corpus=nom, methode=nm, gain=obs, ic_bas=b, ic_haut=hh))

    sortie = BASE / "tables" / "tour36_temoin_global.csv"
    pd.DataFrame(lignes).to_csv(sortie, index=False)
    print(f"\necrit {sortie}")


if __name__ == "__main__":
    main()
