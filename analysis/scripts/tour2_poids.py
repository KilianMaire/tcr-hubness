"""Tour 2 : et si la faiblesse de TCRdist n'etait pas son alphabet mais sa PONDERATION ?

TCRdist pese CDR1, CDR2 et CDR2.5 a 1 et le CDR3 a 3, identiquement sur les deux chaines. Ce
choix vient de Dash et coll. 2017 et n'a jamais ete reoptimise. On decompose donc la distance en
huit blocs (quatre boucles x deux chaines), on cherche les huit poids qui maximisent la
precision au sommet 10 dans le regime HORS FAMILLE, et on valide croise PAR DONNEUR : les poids
appris sur deux donneurs sont notes sur les deux autres. Sans cette separation le chiffre ne
vaudrait rien.
"""
import sys, itertools, json
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, REGIONS, matrice_paires  # noqa: E402
from evaluation import precision_at_k, masque_hors_famille                 # noqa: E402
import distances as dm                                                     # noqa: E402
BASE = ICI.parents[1]
BLOCS = [(r, c) for c in ("a", "b") for r in REGIONS]


def blocs_distance(d, ix, D):
    """Une matrice de distance par (boucle, chaine), sans ponderation."""
    out = {}
    for chaine in ("a", "b"):
        for region in REGIONS:
            garde = {region: (REGIONS[region][0], 1.0)}
            sauve = dict(dm.REGIONS); dm.REGIONS.clear(); dm.REGIONS.update(garde)
            E, w, _ = dm.encode(d, f"seq_{chaine}", f"slots_{chaine}", ix)
            dm.REGIONS.clear(); dm.REGIONS.update(sauve)
            out[(region, chaine)] = matrice_paires(E, w, D)
            print(f"  bloc {region:6s} {chaine} : {E.shape[1]} emplacements", flush=True)
    return out


def score(B, poids, pm, don, msk, sous=None):
    D = np.zeros_like(next(iter(B.values())))
    for w, k in zip(poids, BLOCS):
        if w:
            D += w * B[k]
    if sous is not None:
        return precision_at_k(D[np.ix_(sous, sous)], pm[sous], don[sous], ks=(10,),
                              masque_paires=msk[np.ix_(sous, sous)])["P@10"]
    return precision_at_k(D, pm, don, ks=(10,), masque_paires=msk)["P@10"]


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille(va, vb)
    M, lettres, fond = lit_blosum(); D, ix = table_distance(M, lettres, fond)
    B = blocs_distance(d, ix, D)

    donneurs = sorted(pd.unique(don))
    print(f"donneurs : {donneurs}")
    depart = [1., 1., 1., 3., 1., 1., 1., 3.]
    grille = [0., .25, .5, 1., 2., 3., 5.]
    lignes = []
    for essai in range(2):
        appris = donneurs[essai::2]; teste = donneurs[1 - essai::2]
        ia = np.where(np.isin(don, appris))[0]; it = np.where(np.isin(don, teste))[0]
        poids = list(depart)
        best = score(B, poids, pm, don, msk, ia)
        print(f"\npli {essai}: apprentissage {appris} (n={len(ia)}), test {teste} (n={len(it)})")
        print(f"  depart TCRdist P@10 apprentissage = {best:.4f}")
        for tour in range(3):
            bouge = False
            for j in range(len(BLOCS)):
                for v in grille:
                    if v == poids[j]:
                        continue
                    cand = list(poids); cand[j] = v
                    s = score(B, cand, pm, don, msk, ia)
                    if s > best + 1e-5:
                        best, poids, bouge = s, cand, True
            print(f"  tour {tour}: P@10 apprentissage {best:.4f} poids {poids}", flush=True)
            if not bouge:
                break
        p_ref = score(B, depart, pm, don, msk, it)
        p_app = score(B, poids, pm, don, msk, it)
        print(f"  TEST : TCRdist {p_ref:.4f} -> poids appris {p_app:.4f} "
              f"({100*(p_app-p_ref)/p_ref:+.1f} %)")
        lignes.append(dict(pli=essai, appris=",".join(appris), teste=",".join(teste),
                           poids=json.dumps(poids), p10_ref=p_ref, p10_appris=p_app))
    pd.DataFrame(lignes).to_csv(BASE / "tour2_poids.csv", index=False)


if __name__ == "__main__":
    main()
