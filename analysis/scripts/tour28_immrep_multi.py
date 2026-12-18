"""Tour 28 : la correction est-elle un ADD-ON UTILE A N'IMPORTE QUELLE METRIQUE, sur un banc public ?

Le papier, jusqu'ici, montrait deux choses distinctes : la hubness est une propriete de l'espace
(plusieurs corpus, plusieurs metriques, en RECUPERATION, avec une mesure macro post-hoc et des
intervalles larges au niveau des blocs), et un gain sur IMMREP22 pour une seule metrique. Le test
qui porterait le plus loin est l'intersection des deux : prendre le banc public, dont le protocole
et la metrique sont fixes par d'autres et dont l'AUC est INDUCTIVE et non manipulable, et y passer
PLUSIEURS metriques de base, chacune avec et sans la correction, rien d'autre ne changeant.

Si la correction ameliore une metrique construite a la main, une representation apprise et une
simple distance d'edition, alors ce n'est pas une variante de TCRdist : c'est un post-traitement
que n'importe quel auteur peut ajouter a sa propre methode. C'est la formulation qui vaut d'etre
publiee, et c'est aussi la plus facile a refuter.

Protocole, celui du tour 23 : classifieur = distance au plus proche positif de l'entrainement ;
sigma INDUCTIF (k-ieme voisin dans l'entrainement, des deux cotes) ; AUC par epitope, moyenne sur
les epitopes ; Wilcoxon apparie sur les epitopes.
"""
import os, sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from scipy.stats import wilcoxon, skew, spearmanr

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
    """Indices gardes et lignes en cadre IMGT. Le meme filtre sert a TOUTES les metriques."""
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


def d_tcrdist(tout, brut, T, ix):
    Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
    return matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)


def d_levenshtein(tout, brut, T, ix):
    from rapidfuzz.distance import Levenshtein
    from rapidfuzz import process
    o = []
    for c in ("TRA_CDR3", "TRB_CDR3"):
        v = brut[c].tolist()
        o.append(process.cdist(v, v, scorer=Levenshtein.normalized_distance,
                               dtype=np.float32, workers=-1))
    return o[0] + o[1]


def d_sceptr(tout, brut, T, ix):
    import sceptr
    s = pd.DataFrame({"TRAV": brut.TRAV.values, "CDR3A": brut.TRA_CDR3.values,
                      "TRAJ": brut.TRAJ.values, "TRBV": brut.TRBV.values,
                      "CDR3B": brut.TRB_CDR3.values, "TRBJ": brut.TRBJ.values})
    X = np.asarray(sceptr.calc_cdist_matrix(s, s), dtype=np.float64)
    X = (X + X.T) / 2.0
    np.fill_diagonal(X, 0.0)
    return X


METRIQUES = {"TCRdist (cadre IMGT)": d_tcrdist,
             "CDR3 Levenshtein a+b": d_levenshtein,
             "SCEPTR": d_sceptr}


def main():
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    epitopes = sorted(p.stem for p in (IMMREP / "true_set").glob("*.txt")
                      if (IMMREP / "training_data" / p.name).exists()
                      and (IMMREP / "test_set" / p.name).exists())
    res = []
    for ep in epitopes:
        tr = lit(IMMREP / "training_data" / f"{ep}.txt")
        te = lit(IMMREP / "test_set" / f"{ep}.txt")
        y = lit(IMMREP / "true_set" / f"{ep}.txt").Label.values
        g_tr, c_tr = cadre(tr); g_te, c_te = cadre(te)
        if len(g_te) < 20 or len(set(y[g_te])) < 2:
            continue
        pos = np.where(tr.Label.values[g_tr] == 1)[0]
        if len(pos) < K + 1:
            continue
        n_tr = len(c_tr)
        tout = pd.concat([c_tr, c_te], ignore_index=True)
        brut = pd.concat([tr.iloc[g_tr], te.iloc[g_te]], ignore_index=True)
        y_te = y[g_te]
        ligne = {"epitope": ep, "n_test": len(y_te)}
        for nom, f in METRIQUES.items():
            Dm = f(tout, brut, T, ix)
            D_tt = Dm[:n_tr, :n_tr]; D_et = Dm[n_tr:, :n_tr]
            s_tr = np.maximum(np.sort(np.where(np.eye(n_tr, dtype=bool), np.inf, D_tt),
                                      axis=1)[:, K - 1], 1e-6)
            s_te = np.maximum(np.sort(D_et, axis=1)[:, K - 1], 1e-6)
            ligne[f"{nom} brut"] = roc_auc_score(y_te, -D_et[:, pos].min(axis=1))
            ligne[f"{nom} corrige"] = roc_auc_score(
                y_te, -(D_et / np.sqrt(np.outer(s_te, s_tr)))[:, pos].min(axis=1))
            # structure de hub du cote candidat : combien de fois chaque point d'entrainement
            # entre dans les dix plus proches d'un point de test
            occ = np.bincount(np.argsort(D_et, axis=1)[:, :10].ravel(), minlength=n_tr)
            ligne[f"{nom} asymetrie"] = float(skew(occ))
        res.append(ligne)
        print(f"  {ep:12s} " + "  ".join(
            f"{n}: {ligne[n+' brut']:.3f}->{ligne[n+' corrige']:.3f}" for n in METRIQUES),
            flush=True)
    t = pd.DataFrame(res)
    t.to_csv(BASE / "tables" / "tour28_immrep_multi.csv", index=False)
    print(f"\n=== IMMREP22, {len(t)} epitopes, plus proche positif, correction INDUCTIVE ===")
    print(f"{'metrique de base':24s} {'brut':>8s} {'corrige':>9s} {'delta':>8s}  "
          f"{'ameliore':>8s}  Wilcoxon")
    for nom in METRIQUES:
        a, b = t[f"{nom} brut"], t[f"{nom} corrige"]
        p = wilcoxon(a, b).pvalue
        print(f"{nom:24s} {a.mean():8.4f} {b.mean():9.4f} {b.mean()-a.mean():+8.4f}  "
              f"{int((b > a).sum()):4d}/{len(t):<3d}  p = {p:.4g}")
    d_all, a_all = [], []
    for nom in METRIQUES:
        d_all += list(t[f"{nom} corrige"] - t[f"{nom} brut"])
        a_all += list(t[f"{nom} asymetrie"])
    d_all, a_all = np.array(d_all), np.array(a_all)
    r, pv = spearmanr(a_all, d_all)
    print(f"\n  sur les {len(d_all)} paires (metrique x epitope) : {int((d_all > 0).sum())} "
          f"ameliorees, delta median {np.median(d_all):+.4f}")
    print(f"  le gain suit-il la structure de hub du depart ? Spearman(asymetrie brute, delta) "
          f"= {r:+.3f}, p = {pv:.4g}")
    print("\n  repere publie (evaluation/microaucs.csv) : tcrexab 0,8473 (1er), TCRGP 0,8468 (2e), "
          "tcrdist3 0,8403 (3e), hasard 0,4901")


if __name__ == "__main__":
    main()
