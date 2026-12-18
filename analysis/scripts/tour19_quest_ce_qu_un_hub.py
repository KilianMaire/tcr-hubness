"""Tour 19 : qu'EST-CE qu'un hub, et le gain survit-il quand on le neutralise autrement ?

Le reproche le plus dangereux qu'un relecteur puisse faire : la mise a l'echelle locale ne
corrigerait pas un defaut de l'espace mais un simple artefact de LONGUEUR. Un CDR3 court a peu de
positions ou differer, donc il est proche de tout le monde, donc il devient hub. Si c'est cela,
notre correction se resume a « normaliser par la longueur » et l'histoire est bien plus mince.

Trois contrôles :
  1. DECRIRE les hubs : longueur des CDR3, gene V, distance moyenne aux autres, frequence du gene.
  2. Le gain survit-il si l'on n'autorise que des paires de LONGUEUR APPARIEE (|dl| <= 1 sur les
     deux chaines) ? Si oui, la longueur n'explique pas le gain.
  3. Une simple normalisation par la longueur du CDR3 reproduit-elle le gain ? Si oui, inutile
     d'invoquer la hubness.
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import skew, spearmanr

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                    # noqa: E402
BASE = ICI.parents[1]
NBOOT = 3000


def occurrences(D, k=10):
    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    return np.bincount(np.argsort(Dm, axis=1)[:, :k].ravel(), minlength=len(D))


def prepare(D, pm, don, msk, k=10):
    idx, v = precision_par_requete(D, pm, don, k=k, masque_paires=msk)
    base = np.empty(len(idx))
    for r, i in enumerate(idx):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    return idx, v, base


def analyse(nom, fichier):
    d = pd.read_csv(fichier)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    la = d.cdr3_a.str.len().values; lb = d.cdr3_b.str.len().values
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    Dref = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
    print(f"\n########## {nom} : {len(d)} clonotypes ##########")

    # ---- 1. description des hubs ----
    N = occurrences(Dref, 10)
    moy = Dref.mean(axis=1)
    fa = d.va.map(d.va.value_counts()).values; fb = d.vb.map(d.vb.value_counts()).values
    print("  qui sont les hubs ? correlation de Spearman entre N_10 et :")
    for lab, x in (("longueur CDR3 alpha", la), ("longueur CDR3 beta", lb),
                   ("longueur totale", la + lb), ("distance moyenne aux autres", moy),
                   ("frequence du gene V alpha", fa), ("frequence du gene V beta", fb)):
        r = spearmanr(N, x).statistic
        print(f"    {lab:30s} rho = {r:+.4f}")
    haut = N >= np.percentile(N, 99); bas = N <= np.percentile(N, 1)
    print(f"  centile 99 des hubs (n={haut.sum()}) : CDR3 a+b median "
          f"{np.median((la + lb)[haut]):.1f} | centile 1 (n={bas.sum()}) : "
          f"{np.median((la + lb)[bas]):.1f} | ensemble : {np.median(la + lb):.1f}")

    # ---- 2. gain a longueur appariee ----
    mstrict = masque_hors_famille_stricte(va, vb)
    mlong = (np.abs(la[:, None] - la[None, :]) <= 1) & (np.abs(lb[:, None] - lb[None, :]) <= 1)
    Dloc = echelle_locale(Dref)
    for regime, msk in (("hors famille stricte", mstrict),
                        ("hors famille + LONGUEUR APPARIEE", mstrict & mlong)):
        idx, v0, base = prepare(Dref, pm, don, msk)
        idx2, v1, _ = prepare(Dloc, pm, don, msk)
        if len(idx) == 0 or not (idx == idx2).all():
            print(f"  {regime} : requetes non alignees, saute"); continue
        cle = np.array([f"{a}|{c}" for a, c in zip(pm[idx], don[idx])])
        blocs = {x: np.where(cle == x)[0] for x in np.unique(cle) if (cle == x).sum() >= 40}
        if not blocs:
            print(f"  {regime} : aucun bloc d'au moins 40 requetes"); continue
        gm = lambda v: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                      for i in blocs.values()]))
        rng = np.random.default_rng(20260825)
        tir = {b: rng.integers(0, len(i), (NBOOT, len(i))) for b, i in blocs.items()}
        bo = lambda v: np.array([np.mean([v[i[tir[b][t]]].mean()
                                          / max(base[i[tir[b][t]]].mean(), 1e-9)
                                          for b, i in blocs.items()]) for t in range(NBOOT)])
        dd = bo(v1) - bo(v0)
        lo, hi = np.percentile(dd, [2.5, 97.5])
        print(f"  {regime} ({len(blocs)} blocs, {len(idx)} requetes) : "
              f"{gm(v0):.4f} -> {gm(v1):.4f}  delta {gm(v1)-gm(v0):+.4f} [{lo:+.4f};{hi:+.4f}]"
              + ("  <-- IC exclut zero" if lo > 0 else ""), flush=True)

    # ---- 3. une normalisation par la longueur suffirait-elle ? ----
    tot = (la + lb).astype(np.float64)
    Dlen = Dref / np.sqrt(np.outer(tot, tot))
    idx, v0, base = prepare(Dref, pm, don, mstrict)
    cle = np.array([f"{a}|{c}" for a, c in zip(pm[idx], don[idx])])
    blocs = {x: np.where(cle == x)[0] for x in np.unique(cle) if (cle == x).sum() >= 40}
    gm = lambda v: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                  for i in blocs.values()]))
    print("  une normalisation naive par la longueur reproduit-elle le gain ?")
    for lab, X in (("TCRdist", Dref), ("divise par la longueur", Dlen),
                   ("echelle locale", Dloc)):
        _, v, _ = prepare(X, pm, don, mstrict)
        Nx = occurrences(X, 10)
        print(f"    {lab:24s} gain {gm(v):.4f}  asymetrie N_10 {skew(Nx):+.4f}  "
              f"jamais tires {int((Nx == 0).sum())}")


if __name__ == "__main__":
    analyse("dextrameres ITRAP", BASE / "corpus.csv")
    analyse("VDJdb", BASE / "corpus_vdjdb.csv")
