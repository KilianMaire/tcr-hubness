"""Tour 23 : placer la correction sur un classement PUBLIÉ, celui d'IMMREP22.

Ce que ce tour est, et ce qu'il n'est pas. IMMREP22 est construit à partir de VDJdb (version du
23 juin 2022) : ce n'est donc PAS une réplication indépendante de notre réplication VDJdb. C'est
autre chose, et de valeur : un banc public, avec un protocole fixé par d'autres, une métrique
fixée par d'autres, et vingt-et-une méthodes déjà notées dessus, plus une ligne hasard.
tcrdist3 y est troisième avec une
micro-AUC moyenne de 0,8403.

Protocole, celui du banc. Par épitope : un jeu d'entraînement étiqueté 1/0, un jeu de test, et la
vérité dans true_set. On note chaque TCR de test, on calcule l'AUC, et on moyenne sur les
épitopes.

Notre classifieur est le plus simple possible, volontairement : la distance au plus proche
positif de l'entraînement. La seule variable est la présence ou l'absence de la correction.

**La correction est appliquée de façon INDUCTIVE.** Le sigma d'un point de test est sa distance
au k-ième voisin PARMI L'ENTRAINEMENT, jamais parmi les autres points de test. Calculer sigma sur
le test serait transductif, donc incomparable aux méthodes du banc.
"""
import os, sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from corpus_domaine import domaine                                          # noqa: E402
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
BASE = ICI.parents[1]
IMMREP = Path(os.environ.get("IMMREP", ICI.parents[2] / "data" / "IMMREP"))
K = 20


def lit(f):
    d = pd.read_csv(f, sep="\t")
    for c in ("TRAV", "TRAJ", "TRBV", "TRBJ"):
        d[c] = d[c].astype(str).str.split("*").str[0]
    return d


def cadre(d):
    """Place les TCR dans le cadre IMGT. Rend (indices gardés, matrice alpha, matrice beta)."""
    lignes, garde = [], []
    for n, r in enumerate(d.itertuples()):
        da = domaine(r.TRA_CDR3, r.TRAV, r.TRAJ, "A")
        db = domaine(r.TRB_CDR3, r.TRBV, r.TRBJ, "B")
        if da is None or db is None:
            continue
        garde.append(n)
        lignes.append(dict(seq_a=da[0], seq_b=db[0],
                           slots_a=json.dumps(da[1]), slots_b=json.dumps(db[1])))
    return np.array(garde), pd.DataFrame(lignes)


def main():
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    # true_set contient aussi un fichier global sans jeu d'entrainement : on ne garde que les
    # epitopes ayant les trois fichiers.
    epitopes = sorted(p.stem for p in (IMMREP / "true_set").glob("*.txt")
                      if (IMMREP / "training_data" / p.name).exists()
                      and (IMMREP / "test_set" / p.name).exists())
    res = []
    for ep in epitopes:
        tr = lit(IMMREP / "training_data" / f"{ep}.txt")
        te = lit(IMMREP / "test_set" / f"{ep}.txt")
        vr = lit(IMMREP / "true_set" / f"{ep}.txt")
        y = vr.Label.values
        g_tr, c_tr = cadre(tr); g_te, c_te = cadre(te)
        if len(g_te) < 20 or len(set(y[g_te])) < 2:
            print(f"  {ep}: trop peu de test exploitable, saute"); continue
        tout = pd.concat([c_tr, c_te], ignore_index=True)
        Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
        Dm = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
        n_tr = len(c_tr)
        lab_tr = tr.Label.values[g_tr]
        pos = np.where(lab_tr == 1)[0]
        if len(pos) < K + 1:
            print(f"  {ep}: moins de {K+1} positifs, saute"); continue
        D_tt = Dm[:n_tr, :n_tr]                 # entrainement x entrainement
        D_et = Dm[n_tr:, :n_tr]                 # test x entrainement
        # sigma INDUCTIF : k-ieme voisin dans l'entrainement, des deux cotes
        s_tr = np.sort(np.where(np.eye(n_tr, dtype=bool), np.inf, D_tt), axis=1)[:, K - 1]
        s_te = np.sort(D_et, axis=1)[:, K - 1]
        s_tr = np.maximum(s_tr, 1e-6); s_te = np.maximum(s_te, 1e-6)
        D_et_loc = D_et / np.sqrt(np.outer(s_te, s_tr))
        y_te = y[g_te]
        a0 = roc_auc_score(y_te, -D_et[:, pos].min(axis=1))
        a1 = roc_auc_score(y_te, -D_et_loc[:, pos].min(axis=1))
        res.append(dict(epitope=ep, n_test=len(y_te), n_pos_train=len(pos),
                        auc_brut=a0, auc_echelle=a1, delta=a1 - a0))
        print(f"  {ep:12s} n_test={len(y_te):4d} pos_train={len(pos):4d} "
              f"AUC {a0:.4f} -> {a1:.4f}  ({a1-a0:+.4f})", flush=True)
    t = pd.DataFrame(res)
    t.to_csv(BASE / "tour23_immrep.csv", index=False)
    print(f"\n=== IMMREP22, {len(t)} epitopes, plus proche positif ===")
    print(f"  AUC moyenne, distance brute      : {t.auc_brut.mean():.4f}")
    print(f"  AUC moyenne, avec echelle locale : {t.auc_echelle.mean():.4f}")
    print(f"  delta moyen {t.delta.mean():+.4f} ; ameliore sur "
          f"{int((t.delta > 0).sum())}/{len(t)} epitopes")
    from scipy.stats import wilcoxon
    if len(t) >= 6:
        print(f"  Wilcoxon apparie sur les epitopes : p = "
              f"{wilcoxon(t.auc_brut, t.auc_echelle).pvalue:.4g}")
    print("\n  repere publie (evaluation/microaucs.csv du banc) : tcrdist3 0,8403 (3e sur 21 "
          "methodes notees), meilleur tcrexab 0,8473, hasard 0,4901")


if __name__ == "__main__":
    main()
