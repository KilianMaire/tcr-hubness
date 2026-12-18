"""Tour 25 : la correction tient-elle sur une representation apprise, SCEPTR ?

Le manuscrit ne comparait qu'a TCRdist, ce qui rend legitime la question : la hubness est-elle
un defaut de TCRdist, que se paie tout espace de distance construit a la main, et qu'un modele
appris aurait deja resolu ? SCEPTR (Nagano et al., Cell Systems 2025) est le point de
comparaison attendu : il fait aussi bien ou mieux que TCRdist sur les bancs publies.

Deux choses sont mesurees, sur les MEMES blocs, les MEMES masques et le MEME test apparie :
  1. la structure de hub de l'espace SCEPTR, brute ;
  2. ce que la mise a l'echelle locale, inchangee et toujours a k=20, y ajoute ou y retire.

Un gain ici ferait de la correction un ingredient transversal ; une perte bornerait le resultat
aux distances construites a la main, ce qui reste un resultat, a condition de l'ecrire.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import skew

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                     # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
MIN_BLOC = 40
NBOOT = 4000


def en_forme_sceptr(d):
    """SCEPTR attend ses propres noms de colonnes ; le gene J est facultatif et vaut None."""
    j_a = d.ja.values if "ja" in d.columns else [None] * len(d)
    j_b = d.jb.values if "jb" in d.columns else [None] * len(d)
    return pd.DataFrame({"TRAV": d.va.values, "CDR3A": d.cdr3_a.values, "TRAJ": j_a,
                         "TRBV": d.vb.values, "CDR3B": d.cdr3_b.values, "TRBJ": j_b})


def analyse(nom, fichier):
    import sceptr
    d = pd.read_csv(fichier)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    s = en_forme_sceptr(d)
    D_ref = np.asarray(sceptr.calc_cdist_matrix(s, s), dtype=np.float64)
    D_ref = (D_ref + D_ref.T) / 2.0          # symetrisation, le calcul est numeriquement asymetrique
    np.fill_diagonal(D_ref, 0.0)

    idx0, v0 = precision_par_requete(D_ref, pm, don, masque_paires=msk)
    base = np.empty(len(idx0))
    for r, i in enumerate(idx0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[idx0], don[idx0])])
    blocs = {b: np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= MIN_BLOC}
    gm = lambda v: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                  for i in blocs.values()]))
    rng = np.random.default_rng(20260825)
    tir = {b: rng.integers(0, len(i), (NBOOT, len(i))) for b, i in blocs.items()}
    boot = lambda v: np.array([np.mean([v[i[tir[b][t]]].mean()
                                        / max(base[i[tir[b][t]]].mean(), 1e-9)
                                        for b, i in blocs.items()]) for t in range(NBOOT)])

    def occ(X, k=10):
        Dm = X.copy(); np.fill_diagonal(Dm, np.inf)
        return np.bincount(np.argsort(Dm, axis=1)[:, :k].ravel(), minlength=len(X))

    b0 = boot(v0); g0 = gm(v0); N0 = occ(D_ref)
    print(f"\n########## {nom} : {len(d)} clonotypes, {len(blocs)} blocs ##########")
    print(f"  {'SCEPTR':26s} {g0:.4f}                              "
          f"asym {skew(N0):+.4f}  jamais tires {int((N0 == 0).sum())} sur {len(d)}")
    X = echelle_locale(D_ref)
    idx, v = precision_par_requete(X, pm, don, masque_paires=msk)
    assert (idx == idx0).all()
    dd = boot(v) - b0; lo, hi = np.percentile(dd, [2.5, 97.5])
    N = occ(X)
    print(f"  {'SCEPTR + echelle locale':26s} {gm(v):.4f} delta {gm(v)-g0:+.4f} "
          f"[{lo:+.4f};{hi:+.4f}]" + ("  <-- IC exclut zero" if lo > 0 else "")
          + f"  asym {skew(N):+.4f}  jamais tires {int((N == 0).sum())} sur {len(d)}")
    return [dict(corpus=nom, methode="SCEPTR", gain=g0, delta=0.0, ic_bas=0.0, ic_haut=0.0,
                 asymetrie=float(skew(N0)), jamais_tires=int((N0 == 0).sum())),
            dict(corpus=nom, methode="SCEPTR + echelle locale", gain=gm(v), delta=gm(v) - g0,
                 ic_bas=lo, ic_haut=hi, asymetrie=float(skew(N)),
                 jamais_tires=int((N == 0).sum()))]


def main():
    lignes = analyse("dextrameres ITRAP", CORPUS / "corpus.csv")
    lignes += analyse("VDJdb", CORPUS / "corpus_vdjdb.csv")
    pd.DataFrame(lignes).to_csv(BASE / "tables" / "tour25_sceptr.csv", index=False)


if __name__ == "__main__":
    main()
