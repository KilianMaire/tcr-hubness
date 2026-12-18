"""Tour 31 : l'echelle locale bat-elle une normalisation par PROBABILITE DE GENERATION ?

C'est la question qui decide du sort de ce travail, et elle est binaire.

Ce qu'on sait deja, et qui l'impose. Dash et al. 2017, l'article fondateur de TCRdist, definit
deja la NN-distance, « the average TCRdist between a receptor and its nearest-neighbor receptors
within the repertoire », et rapporte que la densite de recepteurs correle a la probabilite de
generation (R = -0,45). Nos propres mesures confirment : Spearman(N_10, log Pgen) = +0,54 et
+0,50, Spearman(sigma, longueur du CDR3) = +0,40 et +0,37, et la longueur seule comme echelle
recupere 58 pour cent du gain du banc. Les methodes d'enrichissement de voisinage du champ
(ALICE par Pgen, TCRNET par un fond) corrigent explicitement cette quantite depuis des annees, et
elles battent tcrdist3 sur ce terrain (Lupyr et al., Brief Bioinform 2025).

Donc soit notre sigma porte quelque chose que Pgen et la longueur ne portent pas, soit il n'est
qu'un detour pour les retrouver. On tranche par quatre echelles, comparees sur les MEMES blocs,
les MEMES requetes et le MEME test apparie :

  sigma          la notre, distance au vingtieme voisin ;
  Pgen           -log10 de la probabilite de generation du recepteur (OLGA), aucune distance ;
  longueur       longueur totale des deux CDR3, aucune distance ;
  ajustee        la valeur de sigma PREDITE par Pgen et la longueur, par moindres carres ;
  RESIDUELLE     ce qui reste de sigma une fois Pgen et la longueur retires.

La derniere ligne est celle qui decide. Si l'echelle RESIDUELLE gagne encore, alors sigma porte
une information de voisinage que ni Pgen ni la longueur ne contiennent. Si elle ne gagne plus,
la conclusion honnete est que ce travail redecouvre une normalisation par probabilite de
generation, et il faut l'ecrire ainsi.
"""
import os, sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from scipy.stats import wilcoxon, spearmanr

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from corpus_domaine import domaine                                          # noqa: E402
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from evaluation import masque_hors_famille_stricte, precision_par_requete   # noqa: E402
from tour29_fond_externe import lit, cadre                                  # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
IMMREP = Path(os.environ.get("IMMREP", ICI.parents[2] / "data" / "IMMREP"))
K = 20
NBOOT = 4000

import olga.load_model as lm, olga.generation_probability as gp
_RAC = Path(lm.__file__).parent / "default_models"


def _modele(dossier, vj):
    d = _RAC / dossier
    gd = (lm.GenomicDataVJ() if vj else lm.GenomicDataVDJ())
    gd.load_igor_genomic_data(str(d / "model_params.txt"), str(d / "V_gene_CDR3_anchors.csv"),
                              str(d / "J_gene_CDR3_anchors.csv"))
    gm = (lm.GenerativeModelVJ() if vj else lm.GenerativeModelVDJ())
    gm.load_and_process_igor_model(str(d / "model_marginals.txt"))
    return (gp.GenerationProbabilityVJ(gm, gd) if vj else gp.GenerationProbabilityVDJ(gm, gd))


_PA, _PB = _modele("human_T_alpha", True), _modele("human_T_beta", False)


def moins_log_pgen(cdr3a, va, cdr3b, vb):
    """-log10 Pgen des deux chaines. GRAND pour un recepteur rare, PETIT pour un recepteur banal,
    donc de meme sens que sigma, qui est petit dans une region dense."""
    o = np.empty(len(cdr3a))
    for i in range(len(cdr3a)):
        try:
            pa = _PA.compute_aa_CDR3_pgen(cdr3a[i], va[i], None)
            pb = _PB.compute_aa_CDR3_pgen(cdr3b[i], vb[i], None)
        except Exception:
            pa = pb = 0.0
        o[i] = -(np.log10(max(pa, 1e-30)) + np.log10(max(pb, 1e-30)))
    return o


def echelles(D, cdr3a, va, cdr3b, vb, sigma=None, ajuste_sur=None):
    """Rend les cinq echelles. `ajuste_sur` borne l'ajustement des moindres carres a un
    sous-ensemble d'indices, ce qui rend la version inductive sur un decoupage entrainement/test."""
    n = len(cdr3a)
    if sigma is None:
        Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
        sigma = np.maximum(np.sort(Dm, axis=1)[:, K - 1], 1e-6)
    lp = moins_log_pgen(cdr3a, va, cdr3b, vb)
    lo = np.array([len(a) + len(b) for a, b in zip(cdr3a, cdr3b)], dtype=float)
    X = np.c_[np.ones(n), lp, lo]
    y = np.log(sigma)
    i = np.arange(n) if ajuste_sur is None else ajuste_sur
    beta, *_ = np.linalg.lstsq(X[i], y[i], rcond=None)
    pred = X @ beta
    r2 = 1 - ((y[i] - pred[i]) ** 2).sum() / ((y[i] - y[i].mean()) ** 2).sum()
    return {"sigma": sigma,
            "Pgen seul": np.maximum(lp, 1e-6),
            "longueur seule": np.maximum(lo, 1e-6),
            "sigma ajustee par Pgen+longueur": np.maximum(np.exp(pred), 1e-6),
            "sigma RESIDUELLE": np.maximum(np.exp(y - pred), 1e-6)}, r2, lp, lo, sigma


def corpus(nom, fichier, T, ix):
    d = pd.read_csv(CORPUS / fichier)
    pm, don = d.pmhc.values, d.donneur.values
    msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    ech, r2, lp, lo, sg = echelles(D, d.cdr3_a.values, d.va.values, d.cdr3_b.values, d.vb.values)
    i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
    base = np.empty(len(i0))
    for r, i in enumerate(i0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[i0], don[i0])])
    bl = [np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= 40]
    gm = lambda v, blocs: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9) for i in blocs]))
    print(f"\n########## {nom} : {len(d)} recepteurs, {len(bl)} blocs ##########")
    print(f"  log sigma explique par Pgen et longueur : R2 = {r2:.3f} ; "
          f"Spearman(sigma, -log Pgen) = {spearmanr(sg, lp).statistic:+.3f}, "
          f"(sigma, longueur) = {spearmanr(sg, lo).statistic:+.3f}")
    print(f"  {'TCRdist':34s} {gm(v0, bl):.4f}")
    out = []
    for nm, s in ech.items():
        _, v = precision_par_requete(D / np.sqrt(np.outer(s, s)), pm, don, masque_paires=msk)
        rng = np.random.default_rng(20260825)
        h = np.empty(NBOOT)
        for t in range(NBOOT):
            ch = rng.integers(0, len(bl), len(bl))
            tir = [bl[c][rng.integers(0, len(bl[c]), len(bl[c]))] for c in ch]
            h[t] = gm(v, tir) - gm(v0, tir)
        lo_, hi_ = np.percentile(h, [2.5, 97.5])
        print(f"  {nm:34s} {gm(v, bl):.4f}  delta {gm(v, bl)-gm(v0, bl):+.4f} "
              f"[{lo_:+.4f} ; {hi_:+.4f}]" + ("" if lo_ > 0 else ("   <-- IC entierement negatif" if hi_ < 0 else "   <-- contient zero")),
              flush=True)
        out.append(dict(corpus=nom, echelle=nm, gain=gm(v, bl),
                        delta=gm(v, bl) - gm(v0, bl), bas=lo_, haut=hi_, r2=r2))
    return out


def immrep(T, ix):
    print("\n########## IMMREP22, meme question, protocole inductif ##########")
    eps = sorted(p.stem for p in (IMMREP / "true_set").glob("*.txt")
                 if (IMMREP / "training_data" / p.name).exists()
                 and (IMMREP / "test_set" / p.name).exists())
    res = []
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
        tout = pd.concat([c_tr, c_te], ignore_index=True)
        n_tr = len(c_tr)
        Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
        Dm = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
        D_tt, D_et = Dm[:n_tr, :n_tr], Dm[n_tr:, :n_tr]
        s = np.empty(len(tout))
        s[:n_tr] = np.maximum(np.sort(np.where(np.eye(n_tr, dtype=bool), np.inf, D_tt),
                                      axis=1)[:, K - 1], 1e-6)
        s[n_tr:] = np.maximum(np.sort(D_et, axis=1)[:, K - 1], 1e-6)
        br = pd.concat([tr.iloc[g_tr], te.iloc[g_te]], ignore_index=True)
        ech, _, _, _, _ = echelles(Dm, br.TRA_CDR3.values, br.TRAV.values,
                                   br.TRB_CDR3.values, br.TRBV.values, sigma=s,
                                   ajuste_sur=np.arange(n_tr))   # ajustement sur l'ENTRAINEMENT
        y_te = y[g_te]
        r = {"epitope": ep, "brut": roc_auc_score(y_te, -D_et[:, pos].min(axis=1))}
        for nm, u in ech.items():
            r[nm] = roc_auc_score(
                y_te, -(D_et / np.sqrt(np.outer(u[n_tr:], u[:n_tr])))[:, pos].min(axis=1))
        res.append(r)
    t = pd.DataFrame(res)
    print(f"  {len(t)} epitopes")
    out = []
    for c in [x for x in t.columns if x != "epitope"]:
        d_ = t[c] - t["brut"]
        p = 1.0 if c == "brut" else wilcoxon(t["brut"], t[c]).pvalue
        print(f"  {c:34s} AUC {t[c].mean():.4f}  delta {d_.mean():+.4f}  "
              f"ameliore {int((d_ > 0).sum()):2d}/{len(t)}  p = {p:.4g}")
        out.append(dict(corpus="IMMREP22", echelle=c, gain=float(t[c].mean()),
                        delta=float(d_.mean()), bas=np.nan, haut=np.nan, p=p))
    return out


def main():
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    o = corpus("dextrameres ITRAP", "corpus.csv", T, ix)
    o += corpus("VDJdb", "corpus_vdjdb.csv", T, ix)
    o += immrep(T, ix)
    pd.DataFrame(o).to_csv(BASE / "tables" / "tour31_pgen_vs_sigma.csv", index=False)


if __name__ == "__main__":
    main()
