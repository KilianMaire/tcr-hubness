"""Tour 29 : calculer sigma sur un REPERTOIRE DE FOND EXTERNE, et non sur le corpus evalue.

Pourquoi. Deux objections tenaient a la meme cause. (i) Sur les corpus de recuperation, l'echelle
locale est TRANSDUCTIVE : le sigma d'un recepteur est sa distance au vingtieme voisin DANS LE
CORPUS, donc il puise dans la structure germinale que le masque hors famille pretend retirer, et
en deploiement il n'y a pas de corpus. (ii) L'antériorite la plus serieuse, le rayon ajuste au
fond de `tcrdist3`, calibre justement chaque voisinage contre un REPERTOIRE NON ENRICHI externe.
Tant que notre sigma vient du corpus, la comparaison avec elle n'est pas frontale.

Ce tour remplace donc s_i par la distance de i a son vingtieme voisin dans un repertoire de fond
qui ne contient aucune de nos etiquettes. Le corpus evalue n'entre plus du tout dans le calcul de
l'echelle : la correction devient inductive partout, et non plus seulement sur IMMREP22.

Le fond. Les controles negatifs d'IMMREP22 : 15 104 recepteurs apparies uniques, CD8 memoire de
douze donneurs COVID, produits par d'autres et sans rapport avec nos epitopes.

PIEGE, mesure et traite. 57,4 % des recepteurs d'entrainement d'IMMREP22 et 40,6 % de ses
recepteurs de test sont LITTERALEMENT dans ce fond, ce qui n'a rien d'etonnant puisque le banc y
puise ses negatifs. Utiliser le fond tel quel pour l'arm IMMREP ferait calculer sigma sur les
points de test eux-memes. On retire donc du fond, epitope par epitope, tout recepteur present
dans l'entrainement ou le test, et on rapporte combien.
"""
import os, sys, glob, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from scipy.stats import wilcoxon

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from corpus_domaine import domaine                                          # noqa: E402
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                     # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
IMMREP = Path(os.environ.get("IMMREP", ICI.parents[2] / "data" / "IMMREP"))
K = 20
NBOOT = 4000
PAQUET = 512


def charge_fond():
    o = []
    for f in sorted(glob.glob(str(IMMREP / "negativeData_controls" / "*.tsv"))):
        d = pd.read_csv(f, sep="\t")
        if {"TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3"} <= set(d.columns):
            o.append(d[["TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3"]])
    b = pd.concat(o, ignore_index=True)
    for c in ("TRAV", "TRAJ", "TRBV", "TRBJ"):
        b[c] = b[c].astype(str).str.split("*").str[0]
    b["cle"] = b.TRA_CDR3 + "|" + b.TRB_CDR3
    b = b.drop_duplicates("cle").reset_index(drop=True)
    lignes = []
    for r in b.itertuples():
        da = domaine(r.TRA_CDR3, r.TRAV, r.TRAJ, "A")
        db = domaine(r.TRB_CDR3, r.TRBV, r.TRBJ, "B")
        if da is None or db is None:
            continue
        lignes.append(dict(cle=r.cle, seq_a=da[0], seq_b=db[0],
                           slots_a=json.dumps(da[1]), slots_b=json.dumps(db[1])))
    f = pd.DataFrame(lignes)
    print(f"fond externe : {len(b)} recepteurs apparies uniques, {len(f)} en cadre IMGT")
    return f


def sigma_externe(corpus, fond, T, ix, k=K):
    """Distance de chaque point du corpus a son k-ieme voisin DANS LE FOND. Par paquets de lignes,
    la matrice croisee complete etant inutile : seul le k-ieme rang compte."""
    tout = pd.concat([corpus[["seq_a", "seq_b", "slots_a", "slots_b"]],
                      fond[["seq_a", "seq_b", "slots_a", "slots_b"]]], ignore_index=True)
    n = len(corpus)
    s = np.empty(n, dtype=np.float64)
    Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
    for E, w in ((Ea, wa), (Eb, wb)):
        pass
    Dx = {}
    for nomE, (E, w) in (("a", (Ea, wa)), ("b", (Eb, wb))):
        Dxx = np.ones((T.shape[0] + 1, T.shape[1] + 1), dtype=np.float32)
        Dxx[:-1, :-1] = T; Dxx[-1, -1] = 0.0
        Dx[nomE] = (np.where(E < 0, T.shape[0], E).astype(np.int32), w, Dxx)
    for d0 in range(0, n, PAQUET):
        d1 = min(d0 + PAQUET, n)
        bloc = np.zeros((d1 - d0, len(tout) - n), dtype=np.float32)
        for nomE in ("a", "b"):
            Ex, w, Dxx = Dx[nomE]
            for c in range(Ex.shape[1]):
                bloc += w[c] * Dxx[Ex[d0:d1, c][:, None], Ex[n:, c][None, :]]
        s[d0:d1] = np.partition(bloc, k - 1, axis=1)[:, k - 1]
    return np.maximum(s, 1e-6)


def evalue(nom, fichier, fond, T, ix):
    d = pd.read_csv(CORPUS / fichier)
    pm, don = d.pmhc.values, d.donneur.values
    msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
    cle = set(d.cdr3_a + "|" + d.cdr3_b)
    f = fond[~fond.cle.isin(cle)]
    print(f"\n########## {nom} : {len(d)} recepteurs ; fond utilise {len(f)} "
          f"({len(fond)-len(f)} retires pour recouvrement) ##########")
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    s_ext = sigma_externe(d, f, T, ix)
    D_ext = D / np.sqrt(np.outer(s_ext, s_ext))

    idx0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
    base = np.empty(len(idx0))
    for r, i in enumerate(idx0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    k_ = np.array([f"{a}|{b}" for a, b in zip(pm[idx0], don[idx0])])
    bl = [np.where(k_ == b)[0] for b in np.unique(k_) if (k_ == b).sum() >= 40]
    gm = lambda v, blocs: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9) for i in blocs]))
    out = []
    for nm, X in (("TCRdist", D), ("sigma du corpus", echelle_locale(D, K)),
                  ("sigma du FOND externe", D_ext)):
        _, v = precision_par_requete(X, pm, don, masque_paires=msk)
        g = gm(v, bl)
        if nm == "TCRdist":
            g0, v_ref = g, v
            print(f"  {nm:24s} {g:.4f}")
        else:
            rng = np.random.default_rng(20260825)
            h = np.empty(NBOOT)
            for t in range(NBOOT):
                ch = rng.integers(0, len(bl), len(bl))
                tir = [bl[c][rng.integers(0, len(bl[c]), len(bl[c]))] for c in ch]
                h[t] = gm(v, tir) - gm(v_ref, tir)
            lo, hi = np.percentile(h, [2.5, 97.5])
            print(f"  {nm:24s} {g:.4f}  delta {g-g0:+.4f}  IC blocs [{lo:+.4f} ; {hi:+.4f}]"
                  + ("" if lo > 0 else ("   <-- IC entierement negatif" if hi < 0 else "   <-- contient zero")), flush=True)
            out.append(dict(corpus=nom, sigma=nm, gain=g, delta=g - g0, hier_bas=lo, hier_haut=hi))
    return out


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
        lignes.append(dict(cle=f"{r.TRA_CDR3}|{r.TRB_CDR3}", seq_a=da[0], seq_b=db[0],
                           slots_a=json.dumps(da[1]), slots_b=json.dumps(db[1])))
    return np.array(garde), pd.DataFrame(lignes)


def immrep(fond, T, ix):
    print("\n########## IMMREP22, sigma depuis le fond externe ##########")
    eps = sorted(p.stem for p in (IMMREP / "true_set").glob("*.txt")
                 if (IMMREP / "training_data" / p.name).exists()
                 and (IMMREP / "test_set" / p.name).exists())
    res, retires = [], []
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
        vus = set(c_tr.cle) | set(c_te.cle)
        f = fond[~fond.cle.isin(vus)]
        retires.append(len(fond) - len(f))
        tout = pd.concat([c_tr, c_te], ignore_index=True)
        Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
        Dm = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
        n_tr = len(c_tr)
        D_et = Dm[n_tr:, :n_tr]
        s = sigma_externe(tout, f, T, ix)
        s_tr, s_te = s[:n_tr], s[n_tr:]
        y_te = y[g_te]
        a0 = roc_auc_score(y_te, -D_et[:, pos].min(axis=1))
        a1 = roc_auc_score(y_te, -(D_et / np.sqrt(np.outer(s_te, s_tr)))[:, pos].min(axis=1))
        res.append(dict(epitope=ep, brut=a0, fond=a1))
        print(f"  {ep:12s} {a0:.4f} -> {a1:.4f}  ({a1-a0:+.4f})", flush=True)
    t = pd.DataFrame(res)
    print(f"\n  fond ampute de {int(np.mean(retires))} recepteurs en moyenne "
          f"(recouvrement avec le banc)")
    print(f"  AUC moyenne : brut {t.brut.mean():.4f}, sigma du fond {t.fond.mean():.4f} "
          f"({t.fond.mean()-t.brut.mean():+.4f}), ameliore "
          f"{int((t.fond > t.brut).sum())}/{len(t)}, Wilcoxon p = "
          f"{wilcoxon(t.brut, t.fond).pvalue:.4g}")
    print("  rappel tour 23, sigma du corpus d'entrainement : 0,8394 (+0,0303)")
    return [dict(corpus="IMMREP22", sigma="sigma du FOND externe", gain=float(t.fond.mean()),
                 delta=float(t.fond.mean() - t.brut.mean()), hier_bas=np.nan, hier_haut=np.nan)]


def main():
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    fond = charge_fond()
    out = []
    for nom, f in (("dextrameres ITRAP", "corpus.csv"), ("VDJdb", "corpus_vdjdb.csv"),
                   ("McPAS-TCR", "corpus_mcpas.csv")):
        out += evalue(nom, f, fond, T, ix)
    out += immrep(fond, T, ix)
    pd.DataFrame(out).to_csv(BASE / "tables" / "tour29_fond_externe.csv", index=False)


if __name__ == "__main__":
    main()
