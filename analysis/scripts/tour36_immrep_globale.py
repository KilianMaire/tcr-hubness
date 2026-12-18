"""Tour 36 : IMMREP22, quatre variantes. Derive de tour23_immrep.py, MEME protocole.

1 brut, 2 echelle locale (k=20), 3 echelle globale CORRIGEE (moyenne hors diagonale),
4 echelle globale TELLE QU'ECRITE dans tour24 (moyenne d'une ligne contenant np.inf).
Repond a la question que le gain macro ne sait pas trancher : sur le banc INDUCTIF,
l echelle locale bat-elle le temoin global corrige ?
"""
import os, sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
ICI_S = Path(__file__).resolve().parent
sys.path.insert(0, str(ICI_S))
from corpus_domaine import domaine                                          # noqa: E402
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
ICI = Path(__file__).resolve().parents[1] / "tables"
IMMREP = Path(os.environ["IMMREP"])
K = 20


def lit(f):
    d = pd.read_csv(f, sep="\t")
    for c in ("TRAV", "TRAJ", "TRBV", "TRBJ"):
        d[c] = d[c].astype(str).str.split("*").str[0]
    return d


def cadre(d):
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
    epitopes = sorted(p.stem for p in (IMMREP / "true_set").glob("*.txt")
                      if (IMMREP / "training_data" / p.name).exists()
                      and (IMMREP / "test_set" / p.name).exists())
    res = []
    for ep in epitopes:
        tr = lit(IMMREP / "training_data" / f"{ep}.txt")
        te = lit(IMMREP / "test_set" / f"{ep}.txt")
        vr = lit(IMMREP / "true_set" / f"{ep}.txt")
        y = vr.Label.values
        g_tr_i, c_tr = cadre(tr); g_te_i, c_te = cadre(te)
        if len(g_te_i) < 20 or len(set(y[g_te_i])) < 2:
            print(f"  {ep}: trop peu de test exploitable, saute"); continue
        tout = pd.concat([c_tr, c_te], ignore_index=True)
        Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
        Dm = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
        n_tr = len(c_tr)
        lab_tr = tr.Label.values[g_tr_i]
        pos = np.where(lab_tr == 1)[0]
        if len(pos) < K + 1:
            print(f"  {ep}: moins de {K+1} positifs, saute"); continue
        D_tt = Dm[:n_tr, :n_tr]
        D_et = Dm[n_tr:, :n_tr]
        # --- 2. echelle LOCALE, sigma inductif (identique a tour23)
        s_tr = np.sort(np.where(np.eye(n_tr, dtype=bool), np.inf, D_tt), axis=1)[:, K - 1]
        s_te = np.sort(D_et, axis=1)[:, K - 1]
        s_tr = np.maximum(s_tr, 1e-6); s_te = np.maximum(s_te, 1e-6)
        D_loc = D_et / np.sqrt(np.outer(s_te, s_tr))
        # --- 3. echelle GLOBALE CORRIGEE : moyenne HORS diagonale, inductive
        g_tr = np.maximum((D_tt.sum(axis=1) - np.diag(D_tt)) / (n_tr - 1), 1e-6)
        g_te = np.maximum(D_et.mean(axis=1), 1e-6)      # pas de diagonale cote test
        D_glo = D_et / np.sqrt(np.outer(g_te, g_tr))
        # --- 4. echelle globale TELLE QU'ECRITE dans tour24, appliquee a la matrice carree
        Dc = Dm.copy(); np.fill_diagonal(Dc, np.inf)
        gf = np.maximum(Dc.mean(axis=1), 1e-6)
        D_bug = (Dm / np.sqrt(np.outer(gf, gf)))[n_tr:, :n_tr]
        y_te = y[g_te_i]
        sc = lambda X: -X[:, pos].min(axis=1)
        a0 = roc_auc_score(y_te, sc(D_et))
        a1 = roc_auc_score(y_te, sc(D_loc))
        a2 = roc_auc_score(y_te, sc(D_glo))
        a3 = roc_auc_score(y_te, sc(D_bug))
        res.append(dict(epitope=ep, n_test=len(y_te), n_pos_train=len(pos), auc_brut=a0,
                        auc_locale=a1, auc_glob_corr=a2, auc_glob_bug=a3,
                        g_bug_fini=bool(np.isfinite(gf).all()),
                        bug_tout_nul=bool(np.allclose(D_bug, 0.0))))
        print(f"  {ep:12s} n_test={len(y_te):4d} pos={len(pos):4d}  brut {a0:.4f} | "
              f"locale {a1:.4f} | glob_corr {a2:.4f} | glob_bug {a3:.4f}", flush=True)
    t = pd.DataFrame(res)
    t.to_csv(ICI / "tour36_immrep_globale.csv", index=False)
    print(f"\n=== IMMREP22, {len(t)} epitopes, plus proche positif ===")
    for c, nm in [("auc_brut", "1 brut"), ("auc_locale", "2 echelle locale k=20"),
                  ("auc_glob_corr", "3 globale CORRIGEE"), ("auc_glob_bug", "4 globale FAUTIVE")]:
        print(f"  AUC moyenne {nm:26s} : {t[c].mean():.4f}")
    print(f"  delta 3-2 moyen {(t.auc_glob_corr - t.auc_locale).mean():+.4f} ; "
          f"3 > 2 sur {int((t.auc_glob_corr > t.auc_locale).sum())}/{len(t)}")
    print(f"  delta 3-1 moyen {(t.auc_glob_corr - t.auc_brut).mean():+.4f} ; "
          f"delta 2-1 moyen {(t.auc_locale - t.auc_brut).mean():+.4f}")
    print(f"  temoin fautif : g fini partout sur {int(t.g_bug_fini.sum())}/{len(t)} epitopes ; "
          f"matrice identiquement nulle sur {int(t.bug_tout_nul.sum())}/{len(t)}")
    from scipy.stats import wilcoxon
    if len(t) >= 6:
        print(f"  Wilcoxon apparie 1 vs 2 : p = {wilcoxon(t.auc_brut, t.auc_locale).pvalue:.4g}")
        print(f"  Wilcoxon apparie 2 vs 3 : p = "
              f"{wilcoxon(t.auc_locale, t.auc_glob_corr).pvalue:.4g}")
        print(f"  Wilcoxon apparie 1 vs 3 : p = "
              f"{wilcoxon(t.auc_brut, t.auc_glob_corr).pvalue:.4g}")


if __name__ == "__main__":
    main()
