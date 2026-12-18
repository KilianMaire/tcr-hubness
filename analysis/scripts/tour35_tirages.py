"""Tour 35 : keep the bootstrap draws, and the occurrence vectors, instead of two percentiles.

Why this exists. Every delta in this work is estimated by a hierarchical bootstrap over blocks,
and every tour so far reduced its four thousand draws to a 2.5th and a 97.5th percentile before
discarding them. A figure built from those two numbers can only be a dot with a bar through it,
which hides the one thing a reader wants: how much of the distribution sits on the wrong side of
zero. The same applies to the occurrence counts, which the tours summarised as a single skewness.

So this script recomputes, and only persists. It introduces no new estimator, no new corpus and
no new control. The rule it must satisfy is that every point estimate and every interval it
writes reproduces the tour it mirrors, and it prints the tour's tabulated value beside its own so
that the check is visible rather than asserted. Three block rules are in play and they are NOT
interchangeable, so each section states which tour it mirrors and copies that tour's rule:

  section A mirrors tour 34   blocks of at least 40 queries, 30 on McPAS, and 0 < base <= 0.90
  section B mirrors tour 31   blocks of at least 40 queries, no base-rate filter
  section C mirrors tour 24   blocks of at least 40 queries, no base-rate filter

Section C also has to mirror tour 24's RESAMPLING, which is not the hierarchical one. Tour 24
resamples the queries inside each block, with the same resample index reused across methods, and
never resamples the blocks themselves. That interval is therefore narrower than the hierarchical
interval used everywhere else in this work, because it treats the set of blocks as fixed. The
draws written here reproduce tour 24 exactly, so that a figure built from them agrees with the
committed table; the discrepancy in scheme belongs in the note, not in a silent re-estimation.

Outputs land in analysis/draws/ as .npy, with analysis/draws/index.csv naming them.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import skew

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires        # noqa: E402
from evaluation import (famille, masque_hors_famille_stricte,                   # noqa: E402
                        precision_par_requete, echelle_locale)
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
SORTIE = BASE / "draws"
TABLES = BASE / "tables"
K, NBOOT, GRAINE = 20, 4000, 20260825

FICHIERS = {"dextrameres": "corpus.csv", "VDJdb": "corpus_vdjdb.csv", "McPAS": "corpus_mcpas.csv"}
index = []


def ecrit(clef, x, attendu=None, quoi=""):
    SORTIE.mkdir(exist_ok=True)
    np.save(SORTIE / f"{clef}.npy", x)
    if attendu is None:
        print(f"  ecrit {clef:44s} n={len(x)}", flush=True)
        return
    lo, hi = np.percentile(x, [2.5, 97.5])
    # the check is on the two percentiles, and only on them. The mean of the draws is NOT the
    # point estimate: the tour reports the delta measured on the real blocks, and a bootstrap
    # mean differs from it by the resampling bias, a few thousandths here.
    ok = "ok " if max(abs(lo - attendu[1]), abs(hi - attendu[2])) < 5e-4 else "** ECART **"
    print(f"  {ok} {clef:44s} tirages [{lo:+.4f} ; {hi:+.4f}]  moyenne {np.mean(x):+.4f}   "
          f"tour: {attendu[0]:+.4f} [{attendu[1]:+.4f} ; {attendu[2]:+.4f}]", flush=True)
    index.append(dict(clef=clef, quoi=quoi, delta=attendu[0], bas=lo, haut=hi,
                      moyenne_tirages=float(np.mean(x))))


def occurrences(D, k=10):
    Dm = np.where(np.eye(len(D), dtype=bool), np.inf, D)
    return np.bincount(np.argsort(Dm, axis=1, kind="stable")[:, :k].ravel(), minlength=len(D))


def banc(D, pm, don, msk, seuil, filtre_base):
    """Queries, per-query precision of the raw distance, base rates and blocks."""
    i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
    base = np.empty(len(i0))
    for r, i in enumerate(i0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[i0], don[i0])])
    tous = [np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= seuil]
    bl = [i for i in tous if 0 < base[i].mean() <= 0.90] if filtre_base else tous
    return v0, base, bl


def tirages_intra(v0, v1, base, bl):
    """Tour 24's scheme: resample the queries inside each block, keep the blocks fixed, and reuse
    the same resample index across methods so the comparison stays paired."""
    rng = np.random.default_rng(GRAINE)
    tir = [rng.integers(0, len(i), (NBOOT, len(i))) for i in bl]
    def boot(v):
        return np.array([np.mean([v[i[t_[t]]].mean() / max(base[i[t_[t]]].mean(), 1e-9)
                                  for i, t_ in zip(bl, tir)]) for t in range(NBOOT)])
    return boot(v1) - boot(v0)


def tirages(v0, v1, base, bl):
    gm = lambda v, blocs: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9) for i in blocs]))
    rng = np.random.default_rng(GRAINE)
    h = np.empty(NBOOT)
    for t in range(NBOOT):
        ch = rng.integers(0, len(bl), len(bl))
        tir = [bl[c][rng.integers(0, len(bl[c]), len(bl[c]))] for c in ch]
        h[t] = gm(v1, tir) - gm(v0, tir)
    return h


def sans_doublons_beta(d):
    """Same rule as tour 34: drop betas tied to more than one epitope, then dedupe on the beta."""
    b = d.vb.astype(str) + "|" + d.cdr3_b.astype(str)
    g = d.assign(_b=b).groupby("_b").pmhc.nunique()
    amb = set(g[g > 1].index)
    r = d[~b.isin(amb)].assign(_b=b[~b.isin(amb)]).drop_duplicates("_b")
    return r.drop(columns="_b").reset_index(drop=True)


# ------------------------------------------------------------------ A, mirroring tour 34
def section_a(T, ix):
    print("\n########## A. paired and beta-only, mirroring tour 34 ##########")
    ref = pd.read_csv(TABLES / "tour34_beta_seule.csv")
    noms = {"dextrameres": "dextrameres ITRAP", "VDJdb": "VDJdb", "McPAS": "McPAS-TCR"}
    for nom, fichier in FICHIERS.items():
        d = pd.read_csv(CORPUS / fichier)
        Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
        D_ap = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
        dd = sans_doublons_beta(d)
        Eb2, wb2, _ = encode(dd, "seq_b", "slots_b", ix)
        D_be = matrice_paires(Eb2, wb2, T)
        fa, fb = famille(d.va.values), famille(d.vb.values)
        fb2 = famille(dd.vb.values)
        seuil = 30 if nom == "McPAS" else 40
        print(f"\n-- {nom} : {len(d)} recepteurs apparies, {len(dd)} betas non ambigues")
        for regime, D, msk, jeu, tag in (
                ("apparie (repere)", D_ap, (fa[:, None] != fa[None, :]) & (fb[:, None] != fb[None, :]), d, "apparie"),
                ("BETA dedupliquee", D_be, fb2[:, None] != fb2[None, :], dd, "beta")):
            Dc = echelle_locale(D, K)
            ecrit(f"n10_{nom}_{tag}_brut", occurrences(D))
            ecrit(f"n10_{nom}_{tag}_corrige", occurrences(Dc))
            pm, don = jeu.pmhc.values, jeu.donneur.values
            v0, base, bl = banc(D, pm, don, msk, seuil, True)
            _, v1 = precision_par_requete(Dc, pm, don, masque_paires=msk)
            r = ref[(ref.corpus == noms[nom]) & (ref.regime == regime)].iloc[0]
            ecrit(f"delta_{nom}_{tag}", tirages(v0, v1, base, bl),
                  (r.delta, r.bas, r.haut), f"{nom} / {regime}")


# ------------------------------------------------------------------ B, mirroring tour 31
def section_b(T, ix):
    print("\n########## B. the four rival scales, mirroring tour 31 ##########")
    from tour31_pgen_vs_sigma import echelles
    ref = pd.read_csv(TABLES / "tour31_pgen_vs_sigma.csv")
    noms = {"dextrameres": "dextrameres ITRAP", "VDJdb": "VDJdb"}
    for nom in ("dextrameres", "VDJdb"):
        d = pd.read_csv(CORPUS / FICHIERS[nom])
        pm, don = d.pmhc.values, d.donneur.values
        msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
        Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
        D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
        ech, *_ = echelles(D, d.cdr3_a.values, d.va.values, d.cdr3_b.values, d.vb.values)
        v0, base, bl = banc(D, pm, don, msk, 40, False)
        print(f"\n-- {nom} : {len(bl)} blocs")
        u = ref[ref.corpus == noms[nom]].set_index("echelle")
        for e, s in ech.items():
            _, v1 = precision_par_requete(D / np.sqrt(np.outer(s, s)), pm, don, masque_paires=msk)
            r = u.loc[e]
            clef = "ech_" + nom + "_" + e.replace(" ", "_").replace("+", "")
            ecrit(clef, tirages(v0, v1, base, bl), (r.delta, r.bas, r.haut), f"{nom} / {e}")


# ------------------------------------------------------------------ C, mirroring tour 24
def section_c(T, ix):
    print("\n########## C. the neighbouring corrections, mirroring tour 24 ##########")
    from tour24_alternatives import candidat_seul, nicdm, proximite_mutuelle, echelle_globale
    ref = pd.read_csv(TABLES / "tour24_alternatives.csv")
    noms = {"dextrameres": "dextrameres ITRAP", "VDJdb": "VDJdb"}
    for nom in ("dextrameres", "VDJdb"):
        d = pd.read_csv(CORPUS / FICHIERS[nom])
        pm, don = d.pmhc.values, d.donneur.values
        msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
        Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
        D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
        v0, base, bl = banc(D, pm, don, msk, 40, False)
        print(f"\n-- {nom} : {len(bl)} blocs")
        u = ref[ref.corpus == noms[nom]].set_index("methode")
        for m, X in (("echelle locale k=20", echelle_locale(D, K)),
                     ("candidat seul d/sqrt(s_j)", candidat_seul(D)),
                     ("NICDM k=20", nicdm(D)),
                     ("proximite mutuelle", proximite_mutuelle(D)),
                     ("TEMOIN echelle globale", echelle_globale(D))):
            _, v1 = precision_par_requete(X, pm, don, masque_paires=msk)
            r = u.loc[m]
            clef = "alt_" + nom + "_" + m.split()[0].lower().replace("temoin", "globale")
            ecrit(clef, tirages_intra(v0, v1, base, bl), (r.delta, r.ic_bas, r.ic_haut),
                  f"{nom} / {m}")


if __name__ == "__main__":
    demandees = set(sys.argv[1:]) or {"a", "b", "c"}
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    if "a" in demandees:
        section_a(T, ix)
    if "c" in demandees:
        section_c(T, ix)
    if "b" in demandees:
        section_b(T, ix)      # last: OLGA makes it the slow one
    f = SORTIE / "index.csv"
    v = pd.DataFrame(index)
    if f.exists() and demandees != {"a", "b", "c"}:
        v = pd.concat([pd.read_csv(f)[lambda x: ~x.clef.isin(set(v.clef))], v])
    v.to_csv(f, index=False)
    print(f"\n{len(index)} tirages ecrits dans {SORTIE}")
