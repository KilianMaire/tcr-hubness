"""Tour 38 : jusqu'ou la classe des penalites par candidat peut-elle aller ?

Protocole fige avant calcul dans analysis/PREENREGISTREMENT_tour38.md.

Le tour 24 a etabli qu'au rang le facteur de requete s'annule : toute correction divisive
separable se reduit, pour P@k, a une penalite scalaire par candidat. C1, C2 et C4 sont donc trois
choix du meme objet. Ce tour borne ce que ce choix peut donner (partie A), verifie que la
reduction vaut bien pour C2 et C4 (partie B), puis essaie des scalaires motives (partie C).

IMMREP25 est le jeu de validation et n'est touche par aucun calcul d'ici.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires        # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                         # noqa: E402
from tour24_alternatives import nicdm, echelle_globale, occurrences      # noqa: E402
from tour29_fond_externe import charge_fond, sigma_externe                      # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
NBOOT = 4000
GRAINE = 20260825
M_BANNIS = [0, 25, 50, 100, 200, 400, 800]


def blocs_et_base(i0, pm, don, msk, seuil_n):
    """Taux de base par requete et blocs retenus par la regle. Independant de la correction."""
    base = np.empty(len(i0))
    for r, i in enumerate(i0):
        c = np.where(msk[i] & (don == don[i]))[0]
        c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean() if len(c) else 0.0
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[i0], don[i0])])
    tous = {b: np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= seuil_n}
    return base, [i for i in tous.values() if 0 < base[i].mean() <= 0.90], len(tous)


def compare(i0, v0, i1, v1, pm, don, msk, seuil_n, avec_ic=True):
    """Gain macro des deux lectures SUR LES REQUETES COMMUNES, et IC hierarchique apparie.

    L'intersection est necessaire des qu'une correction bannit des candidats : une requete peut
    alors tomber sous les k candidats et disparaitre d'un cote seulement. Comparer sans intersecter
    opposerait deux echantillons differents.
    """
    commun, a, b = np.intersect1d(i0, i1, return_indices=True)
    if len(commun) == 0:
        return None
    w0, w1 = v0[a], v1[b]
    base, bl, n_tous = blocs_et_base(commun, pm, don, msk, seuil_n)
    if len(bl) < 3:
        return None
    gm = lambda v, blocs: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9) for i in blocs]))
    g0, g1 = gm(w0, bl), gm(w1, bl)
    r = dict(blocs=len(bl), ecartes=n_tous - len(bl), n_requetes=len(commun),
             perdues=len(i0) - len(commun), ref=g0, corrige=g1, delta=g1 - g0,
             blocs_ameliores=sum(1 for i in bl if w1[i].mean() > w0[i].mean()))
    if not avec_ic:
        return r
    rng = np.random.default_rng(GRAINE)
    h = np.empty(NBOOT)
    for t in range(NBOOT):
        ch = rng.integers(0, len(bl), len(bl))
        tir = [bl[c][rng.integers(0, len(bl[c]), len(bl[c]))] for c in ch]
        h[t] = gm(w1, tir) - gm(w0, tir)
    lo, hi = np.percentile(h, [2.5, 97.5])
    p = 2 * min((h <= 0).mean(), (h >= 0).mean())
    r.update(bas=float(lo), haut=float(hi), p=max(p, 1.0 / NBOOT))
    return r


def nuisance(D, pm, msk, k=10):
    """Combien de fois un candidat est tire a tort moins combien de fois il est tire a raison.

    QUI CONNAIT LES ETIQUETTES. Sert uniquement a borner la classe, jamais comme methode.
    """
    n = len(D)
    S = np.where(msk, D, np.inf); np.fill_diagonal(S, np.inf)
    nui = np.zeros(n)
    for i in range(n):
        fini = np.where(np.isfinite(S[i]))[0]
        if len(fini) < k:
            continue
        top = fini[np.argsort(S[i, fini], kind="stable")][:k]
        nui[top] += np.where(pm[top] == pm[i], -1.0, 1.0)
    return nui


def ligne(nom, regime, etiquette, r, out):
    if r is None:
        print(f"      {etiquette:34s} moins de 3 blocs retenus, cellule sautee", flush=True)
        return
    ic = ""
    if "bas" in r:
        v = "exclut zero par le haut" if r["bas"] > 0 else \
            ("entierement negatif" if r["haut"] < 0 else "contient zero")
        ic = f"  [{r['bas']:+.4f} ; {r['haut']:+.4f}]  p {r['p']:.4f}  <-- {v}"
    perdu = f"  (-{r['perdues']} req.)" if r["perdues"] else ""
    print(f"      {etiquette:34s} {r['corrige']:.4f}  delta {r['delta']:+.4f}{ic}"
          f"  ({r['blocs_ameliores']}/{r['blocs']}){perdu}", flush=True)
    out.append(dict(corpus=nom, regime=regime, variante=etiquette, **r))


def analyse(nom, fichier, fond, T, ix, seuil_n=40):
    d = pd.read_csv(CORPUS / fichier)
    pm, don = d.pmhc.values, d.donneur.values
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    n = len(d)
    # la cle de recouvrement est celle du tour 29 : cdr3_a|cdr3_b, PAS le domaine complet.
    # Sans ce retrait, sigma serait calcule sur des points du corpus lui-meme.
    f_ext = fond[~fond.cle.isin(set(d.cdr3_a + "|" + d.cdr3_b))]
    print(f"  fond externe utilise : {len(f_ext)} ({len(fond)-len(f_ext)} retires pour recouvrement)",
          flush=True)
    s_ext = np.maximum(sigma_externe(d, f_ext, T, ix), 1e-6)
    N10 = occurrences(D, 10)
    print(f"\n########## {nom} : {n} recepteurs ##########", flush=True)
    out = []
    regimes = [("R1 hors famille V stricte", masque_hors_famille_stricte(d.va.values, d.vb.values)),
               ("R3 toutes paires, meme donneur", np.ones((n, n), bool))]
    for rn, msk in regimes:
        i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
        base, bl, n_tous = blocs_et_base(i0, pm, don, msk, seuil_n)
        g0 = float(np.mean([v0[i].mean() / max(base[i].mean(), 1e-9) for i in bl])) if bl else float("nan")
        print(f"  --- {rn} : {len(bl)} blocs retenus, {n_tous-len(bl)} ecartes, "
              f"TCRdist {g0:.4f} ---", flush=True)

        print("    [A] plafond oracle : bannir les m candidats les plus nuisibles "
              "(connait les etiquettes, irrealisable)", flush=True)
        nui = nuisance(D, pm, msk, 10)
        ordre = np.argsort(-nui)
        for m in M_BANNIS:
            if m == 0:
                continue
            Db = D.copy(); Db[:, ordre[:m]] = np.inf
            im, vm = precision_par_requete(Db, pm, don, masque_paires=msk)
            ligne(nom, rn, f"A oracle m={m}", compare(i0, v0, im, vm, pm, don, msk, seuil_n,
                                                      avec_ic=(m == M_BANNIS[-1])), out)

        print("    [B] la reduction au cote candidat vaut-elle pour C2 et C4 ?", flush=True)
        mu = np.maximum(np.sort(np.where(np.eye(n, dtype=bool), np.inf, D), axis=1)[:, :20]
                        .mean(axis=1), 1e-6)
        g = np.maximum((D.sum(axis=1) - np.diag(D)) / (n - 1), 1e-6)
        for et, plein, moitie in (("B C2 NICDM", nicdm(D, 20), D / np.sqrt(mu)[None, :]),
                                  ("B C4 echelle globale", echelle_globale(D), D / np.sqrt(g)[None, :])):
            ip, vp = precision_par_requete(plein, pm, don, masque_paires=msk)
            im, vm = precision_par_requete(moitie, pm, don, masque_paires=msk)
            rp = compare(i0, v0, ip, vp, pm, don, msk, seuil_n, avec_ic=False)
            rm = compare(i0, v0, im, vm, pm, don, msk, seuil_n, avec_ic=False)
            ok = "identiques" if abs(rp["corrige"] - rm["corrige"]) < 1e-9 else \
                 f"DIFFERENTS ({rp['corrige']:.6f} contre {rm['corrige']:.6f})"
            print(f"      {et:34s} complet {rp['corrige']:.4f} / cote candidat "
                  f"{rm['corrige']:.4f}  -> {ok}", flush=True)
            out.append(dict(corpus=nom, regime=rn, variante=et + " (complet)", **rp))
            out.append(dict(corpus=nom, regime=rn, variante=et + " (cote candidat)", **rm))

        print("    [C] candidates non supervisees, motivees", flush=True)
        cands = [("C5 penalite par N10", D * np.sqrt(1.0 + N10)[None, :]),
                 ("C7 echelle du fond externe", D / np.sqrt(s_ext)[None, :])]
        cands += [(f"C6 echelle locale k={k}", echelle_locale(D, k)) for k in (5, 10, 50, 100)]
        for et, Dc in cands:
            ic_, vc = precision_par_requete(Dc, pm, don, masque_paires=msk)
            ligne(nom, rn, et, compare(i0, v0, ic_, vc, pm, don, msk, seuil_n), out)
    return out


def main():
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    fond = charge_fond()
    o = analyse("dextrameres ITRAP", "corpus.csv", fond, T, ix)
    o += analyse("VDJdb", "corpus_vdjdb.csv", fond, T, ix)
    o += analyse("McPAS-TCR", "corpus_mcpas.csv", fond, T, ix, seuil_n=30)
    pd.DataFrame(o).to_csv(BASE / "tables" / "tour38_plafond.csv", index=False)
    print("\n=== ecrit tour38_plafond.csv ===")


if __name__ == "__main__":
    main()
