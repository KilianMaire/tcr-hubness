"""Tour 33c : separer l'echelle locale en ce que le corpus et un fond quelconque PARTAGENT, et
en ce qui est propre au corpus.

Le tour 33 a montre que le rapport s_corpus / s_fond ne porte rien alors que ses deux composantes
le portent chacune. Le tour 33b a ecarte l'explication paresseuse : le rapport garde 95 % de la
variance de log s_corpus sur VDJdb, il y avait donc de quoi mesurer.

Deux choses restent a faire, et la seconde est une parade a une objection previsible.

  1. Mesurer directement la composante commune. On regresse log s_corpus sur log s_fond et on
     utilise la partie AJUSTEE comme echelle. Reserve a ecrire : cette partie est une fonction
     monotone de s_fond, donc ce test est proche du test « s_fond seul » deja fait ; ce qu'il
     ajoute est le coefficient et la comparaison directe avec le residu, pas une independance.

  2. Refaire le residu SANS imposer le coefficient. L'echelle 7 du tour 33 etait log s_corpus -
     log s_fond, c'est-a-dire un coefficient force a 1. Un relecteur dira que le residu marcherait
     peut-etre avec le bon coefficient. On ajuste donc b par moindres carres et on rejoue.

Le protocole reste inductif sur IMMREP22 : la regression est ajustee sur l'ENTRAINEMENT seul,
puis appliquee aux points de test.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from evaluation import masque_hors_famille_stricte, precision_par_requete   # noqa: E402
from tour29_fond_externe import charge_fond, lit, cadre                     # noqa: E402
from tour33_enrichissement import kieme_et_comptes, K                       # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
IMMREP = Path(os.environ.get("IMMREP", ICI.parents[2] / "data" / "IMMREP"))
NBOOT = 4000


def ajuste(lc, lf):
    """Moindres carres de log s_corpus sur log s_fond. Rend (a, b)."""
    X = np.c_[np.ones(len(lf)), lf]
    beta, *_ = np.linalg.lstsq(X, lc, rcond=None)
    return float(beta[0]), float(beta[1])


def parts(lc, lf, a, b):
    ajust = a + b * lf
    return np.exp(ajust), np.exp(lc - ajust)


def evalue(nom, fichier, fond, T, ix):
    d = pd.read_csv(CORPUS / fichier)
    pm, don = d.pmhc.values, d.donneur.values
    msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
    f = fond[~fond.cle.isin(set(d.cdr3_a + "|" + d.cdr3_b))].reset_index(drop=True)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    Dm = np.where(np.eye(len(d), dtype=bool), np.inf, D)
    sc = np.maximum(np.sort(Dm, axis=1)[:, K - 1], 1e-6)
    sf, _ = kieme_et_comptes(d, f, T, ix, ())
    lc, lf = np.log(sc), np.log(sf)
    a, b = ajuste(lc, lf)
    commun, propre = parts(lc, lf, a, b)
    print(f"\n########## {nom} : {len(d)} recepteurs ##########")
    print(f"  log s_corpus = {a:+.3f} {b:+.3f} * log s_fond   (b force a 1 dans le tour 33)")

    i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
    base = np.empty(len(i0))
    for r_, i in enumerate(i0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r_] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{x}|{y}" for x, y in zip(pm[i0], don[i0])])
    tous = {k: np.where(cle == k)[0] for k in np.unique(cle) if (cle == k).sum() >= 40}
    bl = [i for k, i in tous.items() if 0 < base[i].mean() <= 0.90]
    gm = lambda v, blocs: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9) for i in blocs]))
    g0 = gm(v0, bl)
    rng = np.random.default_rng(20260825)
    tirages = [[bl[c][rng.integers(0, len(bl[c]), len(bl[c]))]
                for c in rng.integers(0, len(bl), len(bl))] for _ in range(NBOOT)]
    print(f"      {'TCRdist':44s} {g0:.4f}")
    out = []
    for nm, s in (("s du corpus", sc), ("s du fond", sf),
                  ("COMMUN (part ajustee par le fond)", commun),
                  ("PROPRE au corpus (residu, b ajuste)", propre)):
        _, v = precision_par_requete(D / np.sqrt(np.outer(s, s)), pm, don, masque_paires=msk)
        g = gm(v, bl)
        h = np.array([gm(v, t) - gm(v0, t) for t in tirages])
        lo, hi = np.percentile(h, [2.5, 97.5])
        print(f"      {nm:44s} {g:.4f}  delta {g-g0:+.4f}  [{lo:+.4f} ; {hi:+.4f}]"
              + ("" if lo > 0 else ("   <-- IC entierement negatif" if hi < 0 else "   <-- contient zero")), flush=True)
        out.append(dict(corpus=nom, echelle=nm, gain=g, delta=g - g0, bas=lo, haut=hi, b=b))
    return out


def immrep(fond, T, ix):
    print("\n########## IMMREP22, inductif : regression ajustee sur l'ENTRAINEMENT seul ##########")
    eps = sorted(p.stem for p in (IMMREP / "true_set").glob("*.txt")
                 if (IMMREP / "training_data" / p.name).exists()
                 and (IMMREP / "test_set" / p.name).exists())
    res, bs = [], []
    for ep in eps:
        tr = lit(IMMREP / "training_data" / f"{ep}.txt")
        te = lit(IMMREP / "test_set" / f"{ep}.txt")
        y = lit(IMMREP / "true_set" / f"{ep}.txt").Label.values
        g_tr, c_tr = cadre(tr); g_te, c_te = cadre(te)
        if len(g_te) < 20 or len(set(y[g_te])) < 2:
            continue
        pos = np.where(tr.Label.values[g_tr] == 1)[0]
        if len(pos) < K + 1:
            continue
        f = fond[~fond.cle.isin(set(c_tr.cle) | set(c_te.cle))].reset_index(drop=True)
        tout = pd.concat([c_tr, c_te], ignore_index=True)
        Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
        Dm = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
        n_tr = len(c_tr)
        D_tt = np.where(np.eye(n_tr, dtype=bool), np.inf, Dm[:n_tr, :n_tr])
        D_et = Dm[n_tr:, :n_tr]
        sc_tr = np.maximum(np.sort(D_tt, axis=1)[:, K - 1], 1e-6)
        sc_te = np.maximum(np.sort(D_et, axis=1)[:, K - 1], 1e-6)
        sf, _ = kieme_et_comptes(tout, f, T, ix, ())
        sf_tr, sf_te = np.maximum(sf[:n_tr], 1e-6), np.maximum(sf[n_tr:], 1e-6)
        a, b = ajuste(np.log(sc_tr), np.log(sf_tr))     # ajuste sur l'entrainement SEUL
        bs.append(b)
        cm_tr, pr_tr = parts(np.log(sc_tr), np.log(sf_tr), a, b)
        cm_te, pr_te = parts(np.log(sc_te), np.log(sf_te), a, b)
        y_te = y[g_te]
        ligne = dict(epitope=ep, brut=roc_auc_score(y_te, -D_et[:, pos].min(axis=1)))
        for nm, ste, str_ in (("s du corpus", sc_te, sc_tr), ("s du fond", sf_te, sf_tr),
                              ("COMMUN", cm_te, cm_tr), ("PROPRE au corpus", pr_te, pr_tr)):
            X = D_et / np.sqrt(np.outer(ste, str_))
            ligne[nm] = roc_auc_score(y_te, -X[:, pos].min(axis=1))
        res.append(ligne)
        print(f"  {ep:12s} brut {ligne['brut']:.4f}  b={b:+.3f}"
              + "".join(f"  {nm}:{ligne[nm]:.4f}" for nm in
                        ("s du corpus", "s du fond", "COMMUN", "PROPRE au corpus")), flush=True)
    t = pd.DataFrame(res)
    print(f"\n  {len(t)} epitopes ; b median {np.median(bs):+.3f}")
    print(f"  {'brut':44s} AUC {t.brut.mean():.4f}")
    out = []
    for nm in ("s du corpus", "s du fond", "COMMUN", "PROPRE au corpus"):
        d_ = t[nm].mean() - t.brut.mean()
        p = wilcoxon(t.brut, t[nm]).pvalue
        print(f"  {nm:44s} AUC {t[nm].mean():.4f}  delta {d_:+.4f}  "
              f"ameliore {int((t[nm] > t.brut).sum()):2d}/{len(t)}  p = {p:.4g}")
        out.append(dict(corpus="IMMREP22", echelle=nm, gain=float(t[nm].mean()),
                        delta=float(d_), bas=np.nan, haut=np.nan, b=float(np.median(bs))))
    t.to_csv(BASE / "tables" / "tour33c_immrep.csv", index=False)
    return out


def main():
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    fond = charge_fond()
    out = []
    for nom, fic in (("dextrameres ITRAP", "corpus.csv"), ("VDJdb", "corpus_vdjdb.csv")):
        out += evalue(nom, fic, fond, T, ix)
    out += immrep(fond, T, ix)
    pd.DataFrame(out).to_csv(BASE / "tables" / "tour33c_composante.csv", index=False)


if __name__ == "__main__":
    main()
