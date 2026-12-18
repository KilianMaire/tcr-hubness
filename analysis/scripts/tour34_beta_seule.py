"""Tour 34 : la hubness et sa correction survivent-elles hors du domaine variable APPARIE ?

Pourquoi ce tour peut couter cher, et pourquoi il faut le faire quand meme. Tout ce qui precede
porte sur le domaine variable complet des DEUX chaines. Or l'ecrasante majorite des donnees de
repertoire reellement disponibles sont du bulk BETA SEUL. Si l'effet ne survit pas la, la portee
du travail est bien plus etroite que la note ne le laisse croire, et c'est une limitation qu'un
relecteur trouvera avant nous.

Il y a une seconde raison, plus interessante. La section 3.6 conclut que notre correction n'est
pas un enrichissement de voisinage, mais avec une reserve explicite : le test a ete mene dans
NOTRE geometrie, appariee et sur le domaine entier, alors que TCRNET et ALICE travaillent sur la
chaine BETA seule. Passer en beta seule nous met dans leur regime, donc la comparaison frontale
cesse d'etre hors sujet. Ce tour est le prealable a cette comparaison, pas encore la comparaison.

Ce qui change, et ce qui ne change pas.
  - La distance est TCRdist restreinte a la beta : CDR1, CDR2 et CDR2.5 du gene V beta a poids
    unite, CDR3 beta a poids 3. Aucune nouvelle machinerie, c'est deja le terme beta de la somme.
  - Le controle germinal ne peut plus exiger des familles V differentes SUR LES DEUX CHAINES,
    puisqu'il n'y en a plus qu'une. On exige donc une famille V beta differente. **Le controle est
    par construction plus faible qu'en apparie**, et il faut le dire : la chaine alpha ne borne
    plus rien, donc une part de la parente germinale que le regime apparie retirait subsiste.
  - Le reste est identique : gain macro a P@10, regle 0 < taux de base <= 0,90, bootstrap
    hierarchique sur les blocs, et sur IMMREP22 le protocole inductif du banc.

On rapporte le diagnostic (asymetrie de N10, jamais retrouves) ET la correction, en beta seule et
en apparie cote a cote, pour que la perte eventuelle soit lisible.

AMENDEMENT, ECRIT APRES LA PREMIERE PASSE ET SIGNALE COMME TEL.

La premiere passe (logs/tour34_passe1.log) est confondue, et lourdement. Un corpus deduplique au
niveau du CLONOTYPE APPARIE ne l'est pas au niveau de la beta : 37,3 % des recepteurs dextrameres
et 16,2 % de ceux de VDJdb partagent leur beta avec un autre recepteur, le plus gros groupe
comptant 187 betas identiques. En geometrie beta seule ces recepteurs sont a DISTANCE NULLE les
uns des autres, ce qui fabrique mecaniquement des hubs enormes : d'ou une asymetrie de N10 de
+8,34 sur les dextrameres contre +1,29 en apparie. La passe 1 mesure donc la structure de
doublons, pas la geometrie beta.

Pire, la duplication n'est pas neutre pour l'etiquette : 20,1 % des recepteurs dextrameres et
3,6 % de ceux de VDJdb portent une beta associee a PLUSIEURS epitopes. La chaine beta seule ne
peut pas les separer, quelle que soit la methode. C'est un fait sur les donnees, pas sur nous, et
il merite d'etre rapporte tel quel.

On ajoute donc un troisieme bras : beta DEDUPLIQUEE, apres retrait des betas ambigues. C'est la
seule lecture beta interpretable. Les deux autres bras sont conserves pour que l'ecart soit
visible.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import skew, wilcoxon
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from evaluation import (famille, precision_par_requete, echelle_locale)     # noqa: E402
from tour29_fond_externe import lit, cadre                                  # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
IMMREP = Path(os.environ.get("IMMREP", ICI.parents[2] / "data" / "IMMREP"))
K = 20
NBOOT = 4000


def occurrences(D, k=10):
    """Combien de fois chaque recepteur entre dans un top-k, et le resume de hubness."""
    Dm = np.where(np.eye(len(D), dtype=bool), np.inf, D)
    voisins = np.argsort(Dm, axis=1, kind="stable")[:, :k]
    n = np.bincount(voisins.ravel(), minlength=len(D))
    return n, float(skew(n)), int((n == 0).sum())


def diagnostic(nom, D_ap, D_be):
    print(f"\n--- {nom} : diagnostic de hubness ---")
    for etiquette, D in (("apparie", D_ap), ("BETA SEULE", D_be)):
        _, s0, z0 = occurrences(D)
        _, s1, z1 = occurrences(echelle_locale(D, K))
        print(f"    {etiquette:11s} asymetrie de N10 {s0:+.4f} -> {s1:+.4f} ; "
              f"jamais retrouves {z0:5d} -> {z1:5d}  (sur {len(D)})")


def sans_doublons_beta(d):
    """Retire les betas associees a plusieurs epitopes, puis deduplique sur la beta."""
    b = d.vb.astype(str) + "|" + d.cdr3_b.astype(str)
    g = d.assign(_b=b).groupby("_b").pmhc.nunique()
    amb = set(g[g > 1].index)
    n_amb = int(b.isin(amb).sum())
    r = d[~b.isin(amb)].assign(_b=b[~b.isin(amb)]).drop_duplicates("_b")
    print(f"  beta dedupliquee : {n_amb} recepteurs ({100*n_amb/len(d):.1f} %) portent une beta "
          f"associee a plusieurs epitopes, retires ; {len(r)} betas uniques restantes")
    return r.drop(columns="_b").reset_index(drop=True)


def evalue(nom, fichier, T, ix):
    d = pd.read_csv(CORPUS / fichier)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D_a = matrice_paires(Ea, wa, T)
    D_b = matrice_paires(Eb, wb, T)
    D_ap = D_a + D_b
    fa, fb = famille(va), famille(vb)
    msk_ap = (fa[:, None] != fa[None, :]) & (fb[:, None] != fb[None, :])
    msk_be = fb[:, None] != fb[None, :]          # controle affaibli, faute d'une seconde chaine
    print(f"\n########## {nom} : {len(d)} recepteurs ##########")
    print(f"  paires candidates : apparie {msk_ap.sum():,} ; beta seule {msk_be.sum():,} "
          f"({msk_be.sum()/max(msk_ap.sum(),1):.1f}x plus, le controle est plus permissif)")
    diagnostic(nom, D_ap, D_b)

    dd = sans_doublons_beta(d)
    Eb2, wb2, _ = encode(dd, "seq_b", "slots_b", ix)
    D_b2 = matrice_paires(Eb2, wb2, T)
    fb2 = famille(dd.vb.values)
    msk_be2 = fb2[:, None] != fb2[None, :]
    print(f"  --- {nom} : diagnostic sur la beta DEDUPLIQUEE ---")
    _, s0, z0 = occurrences(D_b2)
    _, s1, z1 = occurrences(echelle_locale(D_b2, K))
    print(f"    beta dedup.  asymetrie de N10 {s0:+.4f} -> {s1:+.4f} ; "
          f"jamais retrouves {z0:5d} -> {z1:5d}  (sur {len(dd)})")

    out = []
    for regime, D, msk, jeu in (("apparie (repere)", D_ap, msk_ap, d),
                                ("BETA brute", D_b, msk_be, d),
                                ("BETA dedupliquee", D_b2, msk_be2, dd)):
        pm, don = jeu.pmhc.values, jeu.donneur.values
        i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
        base = np.empty(len(i0))
        for r_, i in enumerate(i0):
            c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
            base[r_] = (pm[c] == pm[i]).mean()
        cle = np.array([f"{x}|{y}" for x, y in zip(pm[i0], don[i0])])
        seuil = 30 if nom.startswith("McPAS") else 40
        tous = {k_: np.where(cle == k_)[0] for k_ in np.unique(cle) if (cle == k_).sum() >= seuil}
        bl = [i for k_, i in tous.items() if 0 < base[i].mean() <= 0.90]
        gm = lambda v, blocs: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                             for i in blocs]))
        g0 = gm(v0, bl)
        _, v1 = precision_par_requete(echelle_locale(D, K), pm, don, masque_paires=msk)
        g1 = gm(v1, bl)
        rng = np.random.default_rng(20260825)
        h = np.empty(NBOOT)
        for t in range(NBOOT):
            ch = rng.integers(0, len(bl), len(bl))
            tir = [bl[c][rng.integers(0, len(bl[c]), len(bl[c]))] for c in ch]
            h[t] = gm(v1, tir) - gm(v0, tir)
        lo, hi = np.percentile(h, [2.5, 97.5])
        pos = sum(1 for i in bl if v1[i].mean() > v0[i].mean())
        print(f"  {regime:18s} {len(bl):2d} blocs  {g0:.4f} -> {g1:.4f}  delta {g1-g0:+.4f}  "
              f"[{lo:+.4f} ; {hi:+.4f}]"
              + ("" if lo > 0 else ("   <-- IC entierement negatif" if hi < 0
                                    else "   <-- contient zero"))
              + f"  ({pos}/{len(bl)} blocs)", flush=True)
        out.append(dict(corpus=nom, regime=regime, blocs=len(bl), brut=g0, corrige=g1,
                        delta=g1 - g0, bas=lo, haut=hi, blocs_ameliores=pos))
    return out


def immrep(T, ix):
    print("\n########## IMMREP22, inductif, apparie contre beta seule ##########")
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
        Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
        Ma, Mb = matrice_paires(Ea, wa, T), matrice_paires(Eb, wb, T)
        n_tr = len(c_tr); y_te = y[g_te]
        # en beta seule, un point de test dont la beta est DEJA dans l'entrainement est une fuite
        b_tr = set(tr.TRB_CDR3.values[g_tr]); b_te = te.TRB_CDR3.values[g_te]
        fuite = float(np.mean([x in b_tr for x in b_te]))
        ligne = dict(epitope=ep)
        for etiquette, M in (("apparie", Ma + Mb), ("beta", Mb)):
            D_tt = np.where(np.eye(n_tr, dtype=bool), np.inf, M[:n_tr, :n_tr])
            D_et = M[n_tr:, :n_tr]
            s_tr = np.maximum(np.sort(D_tt, axis=1)[:, K - 1], 1e-6)
            s_te = np.maximum(np.sort(D_et, axis=1)[:, K - 1], 1e-6)
            ligne[f"{etiquette}_brut"] = roc_auc_score(y_te, -D_et[:, pos].min(axis=1))
            X = D_et / np.sqrt(np.outer(s_te, s_tr))
            ligne[f"{etiquette}_corrige"] = roc_auc_score(y_te, -X[:, pos].min(axis=1))
        res.append(ligne)
        ligne["fuite_beta"] = fuite
        print(f"  {ep:12s} apparie {ligne['apparie_brut']:.4f}->{ligne['apparie_corrige']:.4f}"
              f"   beta {ligne['beta_brut']:.4f}->{ligne['beta_corrige']:.4f}"
              f"   beta de test deja vue a l'entrainement : {100*fuite:.1f} %", flush=True)
    t = pd.DataFrame(res)
    out = []
    print(f"\n  {len(t)} epitopes ; beta de test deja presente a l'entrainement : "
          f"{100*t.fuite_beta.mean():.1f} % en moyenne, max {100*t.fuite_beta.max():.1f} %")
    for etiquette in ("apparie", "beta"):
        b, c = t[f"{etiquette}_brut"].mean(), t[f"{etiquette}_corrige"].mean()
        p = wilcoxon(t[f"{etiquette}_brut"], t[f"{etiquette}_corrige"]).pvalue
        print(f"  {etiquette:8s} AUC {b:.4f} -> {c:.4f}  delta {c-b:+.4f}  ameliore "
              f"{int((t[f'{etiquette}_corrige'] > t[f'{etiquette}_brut']).sum()):2d}/{len(t)}  "
              f"p = {p:.4g}")
        out.append(dict(corpus="IMMREP22", regime=etiquette, blocs=len(t), brut=float(b),
                        corrige=float(c), delta=float(c - b), bas=np.nan, haut=np.nan,
                        blocs_ameliores=int((t[f'{etiquette}_corrige']
                                             > t[f'{etiquette}_brut']).sum())))
    t.to_csv(BASE / "tables" / "tour34_immrep.csv", index=False)
    return out


def main():
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    out = []
    for nom, fic in (("dextrameres ITRAP", "corpus.csv"), ("VDJdb", "corpus_vdjdb.csv"),
                     ("McPAS-TCR", "corpus_mcpas.csv")):
        out += evalue(nom, fic, T, ix)
    out += immrep(T, ix)
    pd.DataFrame(out).to_csv(BASE / "tables" / "tour34_beta_seule.csv", index=False)


if __name__ == "__main__":
    main()
