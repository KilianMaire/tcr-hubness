"""Tour 37 : la correction tient-elle hors du regime diagnostique, et laquelle ?

Protocole fige avant calcul dans analysis/PREENREGISTREMENT_tour37.md. 3 corpus x 3 regimes x
4 corrections candidates, gain macro a P@10, regle des blocs, bootstrap hierarchique apparie.

Le regime R3 n'applique aucun masque : c'est le cas d'usage, et c'est la seule cellule qui decide
si la limitation 6 du manuscrit tombe ou tient. R1 est le regime publie, R2 un intermediaire.

Toutes les cellules sont ecrites, y compris les candidates perdantes.
"""
import os, sys
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from evaluation import (masque_hors_famille_stricte, masque_hors_famille,
                        precision_par_requete, echelle_locale)              # noqa: E402
from tour24_alternatives import nicdm, proximite_mutuelle, echelle_globale  # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
K = 20
NBOOT = 4000
GRAINE = 20260825


def corrections(D):
    """Les quatre candidates, plus la reference. Ordre fige par le pre-enregistrement."""
    return [("C0 TCRdist", D),
            ("C1 echelle locale k=20", echelle_locale(D, K)),
            ("C2 NICDM k=20", nicdm(D, K)),
            ("C3 proximite mutuelle", proximite_mutuelle(D)),
            ("C4 echelle globale", echelle_globale(D))]


def cellule(nom, D_ref, D_test, pm, don, msk, seuil_n):
    """Gain macro des deux matrices sur le meme jeu de blocs, et IC hierarchique apparie."""
    i0, v0 = precision_par_requete(D_ref, pm, don, masque_paires=msk)
    i1, v1 = precision_par_requete(D_test, pm, don, masque_paires=msk)
    # l'appariement est le coeur du bootstrap : si les deux matrices ne notaient pas les memes
    # requetes, v1 - v0 comparerait deux echantillons differents sans que rien ne le signale.
    assert np.array_equal(i0, i1), f"requetes desappariees : {len(i0)} contre {len(i1)}"
    base = np.empty(len(i0))
    for r, i in enumerate(i0):
        c = np.where(msk[i] & (don == don[i]))[0] if msk is not None \
            else np.where(don == don[i])[0]
        c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[i0], don[i0])])
    tous = {b: np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= seuil_n}
    b = [i for i in tous.values() if 0 < base[i].mean() <= 0.90]
    if len(b) < 3:
        return None
    gm = lambda v, blocs: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9) for i in blocs]))
    g0, g1 = gm(v0, b), gm(v1, b)
    rng = np.random.default_rng(GRAINE)
    h = np.empty(NBOOT)
    for t in range(NBOOT):
        ch = rng.integers(0, len(b), len(b))
        tir = [b[c][rng.integers(0, len(b[c]), len(b[c]))] for c in ch]
        h[t] = gm(v1, tir) - gm(v0, tir)
    lo, hi = np.percentile(h, [2.5, 97.5])
    # p bilateral par inversion du bootstrap, borne par 1/NBOOT
    p = 2 * min((h <= 0).mean(), (h >= 0).mean())
    return dict(blocs=len(b), ecartes=len(tous) - len(b), tcrdist=g0, corrige=g1,
                delta=g1 - g0, bas=float(lo), haut=float(hi), p=max(p, 1.0 / NBOOT),
                blocs_ameliores=sum(1 for i in b if v1[i].mean() > v0[i].mean()))


def holm(ps):
    """Holm-Bonferroni, rend les p ajustes dans l'ordre d'entree."""
    o = sorted(range(len(ps)), key=lambda i: ps[i])
    aj = [0.0] * len(ps); courant = 0.0
    for r, i in enumerate(o):
        courant = max(courant, (len(ps) - r) * ps[i])
        aj[i] = min(1.0, courant)
    return aj


def analyse(nom, fichier, seuil_n=40):
    d = pd.read_csv(CORPUS / fichier)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    cand = corrections(D)
    regimes = [("R1 hors famille V stricte", masque_hors_famille_stricte(va, vb)),
               ("R2 gene V different", masque_hors_famille(va, vb)),
               ("R3 toutes paires, meme donneur", np.ones((len(d), len(d)), bool))]
    print(f"\n########## {nom} : {len(d)} recepteurs ##########", flush=True)
    out = []
    for rn, msk in regimes:
        lignes = []
        for cn, Dc in cand[1:]:
            r = cellule(nom, D, Dc, pm, don, msk, seuil_n)
            if r is None:
                print(f"  {rn:32s} {cn:24s} moins de 3 blocs retenus, cellule sautee")
                continue
            lignes.append(dict(corpus=nom, regime=rn, correction=cn, **r))
        if not lignes:
            continue
        for l, pa in zip(lignes, holm([l["p"] for l in lignes])):
            l["p_holm"] = pa
        print(f"  --- {rn} : {lignes[0]['blocs']} blocs retenus, "
              f"{lignes[0]['ecartes']} ecartes par la regle, TCRdist {lignes[0]['tcrdist']:.4f} ---")
        for l in lignes:
            v = "IC exclut zero par le haut" if l["bas"] > 0 else \
                ("IC entierement negatif" if l["haut"] < 0 else "contient zero")
            print(f"      {l['correction']:24s} {l['corrige']:.4f}  delta {l['delta']:+.4f}  "
                  f"[{l['bas']:+.4f} ; {l['haut']:+.4f}]  p_holm {l['p_holm']:.4f}  "
                  f"({l['blocs_ameliores']}/{l['blocs']})  <-- {v}", flush=True)
        out += lignes
    return out


def main():
    o = analyse("dextrameres ITRAP", "corpus.csv")
    o += analyse("VDJdb", "corpus_vdjdb.csv")
    o += analyse("McPAS-TCR", "corpus_mcpas.csv", seuil_n=30)
    t = pd.DataFrame(o)
    t.to_csv(BASE / "tables" / "tour37_regimes.csv", index=False)
    print("\n=== verdict selon la regle pre-enregistree : 9 cellules sur 9, IC excluant zero "
          "par le haut ET p_holm < 0,05 ===")
    for c in sorted(t.correction.unique()):
        s = t[t.correction == c]
        gag = s[(s.bas > 0) & (s.p_holm < 0.05)]
        r3 = s[s.regime.str.startswith("R3")]
        r3g = r3[(r3.bas > 0) & (r3.p_holm < 0.05)]
        print(f"  {c:24s} {len(gag)}/{len(s)} cellules ; dont R3 : {len(r3g)}/{len(r3)}"
              + ("   <== UNIVERSELLE" if len(gag) == len(s) == 9 else ""))


if __name__ == "__main__":
    main()
