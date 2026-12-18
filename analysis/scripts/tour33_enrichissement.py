"""Tour 33 : l'echelle locale est-elle une reformulation de l'enrichissement de voisinage ?

C'est la limite n.7 de la note, et la seule dont l'issue peut encore RETIRER la nouveaute du
travail. ALICE et TCRNET ne font pas notre tache (detection non supervisee sur UN repertoire,
sans etiquette), donc les mettre sur notre protocole n'aurait aucun sens. La question qui compte
est mecaniste : la quantite qui porte notre gain est-elle celle que l'enrichissement de voisinage
normalise ?

On sait deja la moitie de la reponse. Le nul d'ALICE est la Pgen, et la Pgen employee comme
echelle DEGRADE (tour 31 : -0,1959 sur VDJdb). Il reste le versant TCRNET, dont le nul n'est pas
la Pgen mais un REPERTOIRE DE CONTROLE. C'est ce versant que ce tour teste.

DESSIN, FIXE AVANT DE REGARDER LES RESULTATS.

  Rayon. R est defini sur le FOND SEUL, jamais sur un corpus : c'est la mediane, sur un
  echantillon de recepteurs du fond, de la distance a leur vingtieme voisin dans le fond. Donc
  « le rayon qui contient vingt voisins de fond pour un recepteur typique ». Aucun parametre
  nouveau n'est regle : c'est le meme k = 20 par defaut que partout ailleurs. Balayage a 0,8 R,
  R et 1,2 R rapporte, calcule dans la meme passe.

  Comptages, par recepteur i du corpus :
    n_obs(i)  voisins DANS LE CORPUS a moins de R (soi-meme exclu)
    n_fond(i) voisins DANS LE FOND a moins de R
    n_att(i)  attendu si le corpus etait un echantillon quelconque de sequences de type TCR,
              soit n_fond(i) * (N_corpus - 1) / N_fond
    r(i)      enrichissement observe/attendu, (n_obs + 1) / (n_att + 1)

  Echelles comparees, toutes injectees a la place de s dans d / sqrt(s_i s_j) :
    1  sigma du corpus                 repere connu
    2  sigma du fond externe           repere connu
    3  1 / (1 + n_obs)                 densite du CORPUS, en comptage
    4  1 / (1 + n_fond)                densite du FOND, en comptage
    5  1 / r                           enrichissement TCRNET, sens direct
    6  r                               enrichissement TCRNET, sens inverse

  Les deux sens de l'enrichissement sont rapportes parce que, contrairement a la densite ou s
  fixe le signe, le sens attendu n'est pas evident a priori. La lecture retenue est donc la
  CONSERVATRICE : on ne conclura que l'enrichissement ne reproduit pas l'effet que si AUCUN des
  deux sens ne le reproduit.

  Ce qu'on attend de chaque issue, ecrit d'avance :
    - si 5 ou 6 reproduit le gain, notre correction EST une operation d'enrichissement, et la
      nouveaute de la note tombe ; il faudra le dire ;
    - si 4 le reproduit et pas 5 ni 6, l'ingredient actif est la densite de fond, une quantite
      qui ne contient AUCUN terme du corpus, donc structurellement pas un enrichissement.

  Correlations. Le diagnostic le plus direct ne passe pas par le gain mais par Spearman entre
  log s et log r : deux quantites decorrelees ne peuvent pas etre la meme operation.

AMENDEMENT, ECRIT APRES AVOIR VU LES RESULTATS DE LA PREMIERE PASSE, ET SIGNALE COMME TEL.

Le dessin ci-dessus ne tranche pas, et son propre temoin le montre. L'echelle 4, la densite du
FOND en comptage, ECHOUE (-0,1580 d'AUC sur IMMREP22) la ou l'echelle 2, la MEME information de
fond exprimee en rayon, REUSSIT (+0,0366). Meme information, forme fonctionnelle differente,
verdict oppose. Ce que la premiere passe a donc mesure n'est pas « enrichissement contre
densite » mais « comptage contre rayon » : un comptage a rayon fixe est grossierement discret,
une fraction importante des recepteurs n'a aucun voisin et recoit donc la meme echelle constante,
ce qui aplatit la correction. L'echec des echelles 5 et 6 n'est pas imputable a l'enrichissement.

On ajoute donc la forme correcte, l'enrichissement exprime DANS LA MEME FORME FONCTIONNELLE que
s, c'est-a-dire en rayon et non en comptage :

    7  s_corpus / s_fond      combien le voisinage du corpus est-il plus serre que celui du fond
    8  s_fond / s_corpus      le sens inverse

C'est exactement la structure de l'enrichissement, observe rapporte a l'attendu, mais construite
sur les deux quantites dont on sait deja SEPAREMENT qu'elles portent le gain (echelles 1 et 2).
Le test devient donc net : si le RAPPORT detruit l'effet alors que ses deux composantes le
portent, c'est que diviser par le fond annule l'information, et l'operation d'enrichissement
n'est pas la notre. Si le rapport le porte, elle l'est.

RESERVE A ECRIRE DANS LA NOTE. TCRNET travaille d'ordinaire sur la chaine beta seule, a distance
de Hamming 1 sur le CDR3. Ce tour calcule une statistique d'enrichissement de la MEME FAMILLE
dans NOTRE geometrie, appariee et sur le domaine entier. Cela repond a la question mecaniste ;
cela ne remplace pas une comparaison en bonne et due forme sur la tache de TCRNET.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from evaluation import masque_hors_famille_stricte, precision_par_requete   # noqa: E402
from tour29_fond_externe import charge_fond, lit, cadre                     # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
IMMREP = Path(os.environ.get("IMMREP", ICI.parents[2] / "data" / "IMMREP"))
K = 20
NBOOT = 4000
PAQUET = 512
FACTEURS = (0.8, 1.0, 1.2)
COLS = ["seq_a", "seq_b", "slots_a", "slots_b"]


def blocs_croises(A, B, T, ix):
    """Rend les blocs de distances croisees entre les lignes de A et toutes celles de B."""
    tout = pd.concat([A[COLS], B[COLS]], ignore_index=True)
    n = len(A)
    Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
    prep = []
    for E, w in ((Ea, wa), (Eb, wb)):
        Dxx = np.ones((T.shape[0] + 1, T.shape[1] + 1), dtype=np.float32)
        Dxx[:-1, :-1] = T; Dxx[-1, -1] = 0.0
        prep.append((np.where(E < 0, T.shape[0], E).astype(np.int32), w, Dxx))
    for d0 in range(0, n, PAQUET):
        d1 = min(d0 + PAQUET, n)
        bloc = np.zeros((d1 - d0, len(tout) - n), dtype=np.float32)
        for Ex, w, Dxx in prep:
            for c in range(Ex.shape[1]):
                bloc += w[c] * Dxx[Ex[d0:d1, c][:, None], Ex[n:, c][None, :]]
        yield d0, d1, bloc


def kieme_et_comptes(A, B, T, ix, rayons, k=K, soi=False):
    """Une seule passe : distance au k-ieme voisin dans B, et comptages sous chaque rayon.

    soi=True quand A est inclus dans B : le zero de la diagonale est alors retire du comptage
    et le k-ieme rang est decale d'un cran.
    """
    n = len(A)
    s = np.empty(n)
    c = {R: np.zeros(n, dtype=np.int32) for R in rayons}
    rang = k if soi else k - 1
    for d0, d1, bloc in blocs_croises(A, B, T, ix):
        s[d0:d1] = np.partition(bloc, rang, axis=1)[:, rang]
        for R in rayons:
            c[R][d0:d1] = (bloc < R).sum(axis=1) - (1 if soi else 0)
    return np.maximum(s, 1e-6), c


def rayon_du_fond(fond, T, ix, graine=20260826, n_ech=1500):
    """R : mediane, sur un echantillon du fond, de la distance au vingtieme voisin DANS LE FOND."""
    rng = np.random.default_rng(graine)
    ech = fond.iloc[rng.choice(len(fond), min(n_ech, len(fond)), replace=False)]
    s, _ = kieme_et_comptes(ech.reset_index(drop=True), fond, T, ix, (), soi=True)
    R = float(np.median(s))
    print(f"rayon du fond : R = {R:.4f} (mediane du {K}-ieme voisin sur {len(ech)} recepteurs "
          f"tires du fond de {len(fond)})")
    return R


def echelles(n_obs, n_fond, n_corpus, n_fond_total, s_corpus, s_fond):
    n_att = n_fond * (n_corpus - 1) / max(n_fond_total, 1)
    r = (n_obs + 1.0) / (n_att + 1.0)
    return {
        "1 sigma du corpus": s_corpus,
        "2 sigma du fond externe": s_fond,
        "3 densite du CORPUS (comptage)": 1.0 / (1.0 + n_obs),
        "4 densite du FOND (comptage)": 1.0 / (1.0 + n_fond),
        "5 enrichissement TCRNET (sens direct)": 1.0 / r,
        "6 enrichissement TCRNET (sens inverse)": r,
        "7 rapport des rayons corpus/fond": s_corpus / s_fond,
        "8 rapport des rayons fond/corpus": s_fond / s_corpus,
    }, r, n_att


def evalue(nom, fichier, fond, T, ix, R):
    d = pd.read_csv(CORPUS / fichier)
    pm, don = d.pmhc.values, d.donneur.values
    msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
    f = fond[~fond.cle.isin(set(d.cdr3_a + "|" + d.cdr3_b))].reset_index(drop=True)
    print(f"\n########## {nom} : {len(d)} recepteurs ; fond {len(f)} "
          f"({len(fond)-len(f)} retires pour recouvrement) ##########")

    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    Dm = np.where(np.eye(len(d), dtype=bool), np.inf, D)
    s_corpus = np.maximum(np.sort(Dm, axis=1)[:, K - 1], 1e-6)

    rayons = tuple(round(a * R, 6) for a in FACTEURS)
    s_fond, c_fond = kieme_et_comptes(d, f, T, ix, rayons)
    n_obs = {Rx: (Dm < Rx).sum(axis=1) for Rx in rayons}

    i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
    base = np.empty(len(i0))
    for r_, i in enumerate(i0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r_] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[i0], don[i0])])
    tous = {b: np.where(cle == b)[0] for b in np.unique(cle) if (cle == b).sum() >= 40}
    bl = [i for b, i in tous.items() if 0 < base[i].mean() <= 0.90]
    gm = lambda v, blocs: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9) for i in blocs]))
    g0 = gm(v0, bl)
    rng = np.random.default_rng(20260825)
    tirages = []
    for _ in range(NBOOT):
        ch = rng.integers(0, len(bl), len(bl))
        tirages.append([bl[c][rng.integers(0, len(bl[c]), len(bl[c]))] for c in ch])

    out = []
    for a, Rx in zip(FACTEURS, rayons):
        ech, r_enr, n_att = echelles(n_obs[Rx], c_fond[Rx], len(d), len(f), s_corpus, s_fond)
        print(f"\n  --- rayon {a:.1f} R = {Rx:.4f} : n_obs median {np.median(n_obs[Rx]):.0f}, "
              f"n_fond median {np.median(c_fond[Rx]):.0f}, attendu median {np.median(n_att):.1f}, "
              f"enrichissement median {np.median(r_enr):.2f} ---")
        rho_r = spearmanr(np.log(s_corpus), np.log(r_enr)).statistic
        rho_f = spearmanr(np.log(s_corpus), np.log(c_fond[Rx] + 1.0)).statistic
        print(f"      Spearman(log sigma corpus, log enrichissement) = {rho_r:+.3f} ; "
              f"(log sigma corpus, log densite de fond) = {rho_f:+.3f}")
        print(f"      {'TCRdist':40s} {g0:.4f}")
        for nm, s in ech.items():
            _, v = precision_par_requete(D / np.sqrt(np.outer(s, s)), pm, don, masque_paires=msk)
            g = gm(v, bl)
            h = np.array([gm(v, t) - gm(v0, t) for t in tirages])
            lo, hi = np.percentile(h, [2.5, 97.5])
            print(f"      {nm:40s} {g:.4f}  delta {g-g0:+.4f}  [{lo:+.4f} ; {hi:+.4f}]"
                  + ("" if lo > 0 else ("   <-- IC entierement negatif" if hi < 0 else "   <-- contient zero")), flush=True)
            out.append(dict(corpus=nom, facteur=a, rayon=Rx, echelle=nm, gain=g, delta=g - g0,
                            bas=lo, haut=hi, rho_sigma_enrichissement=rho_r,
                            rho_sigma_densite_fond=rho_f))
    return out


def immrep(fond, T, ix, R):
    """Meme question sur le banc public, en INDUCTIF : les comptages d'un point de test se font
    dans l'ENTRAINEMENT et dans le fond, jamais parmi les autres points de test."""
    print(f"\n########## IMMREP22, protocole inductif, rayon R = {R:.4f} ##########")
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
        f = fond[~fond.cle.isin(set(c_tr.cle) | set(c_te.cle))].reset_index(drop=True)
        tout = pd.concat([c_tr, c_te], ignore_index=True)
        Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
        Dm = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
        n_tr = len(c_tr)
        D_tt = np.where(np.eye(n_tr, dtype=bool), np.inf, Dm[:n_tr, :n_tr])
        D_et = Dm[n_tr:, :n_tr]
        s_tr = np.maximum(np.sort(D_tt, axis=1)[:, K - 1], 1e-6)
        s_te = np.maximum(np.sort(D_et, axis=1)[:, K - 1], 1e-6)
        # comptages INDUCTIFS : cote entrainement contre l'entrainement, cote test contre
        # l'entrainement seul ; le fond sert de reference dans les deux cas
        o_tr = (D_tt < R).sum(axis=1)
        o_te = (D_et < R).sum(axis=1)
        sf, cf = kieme_et_comptes(tout, f, T, ix, (R,))
        f_tr, f_te = cf[R][:n_tr], cf[R][n_tr:]
        e_tr, _, _ = echelles(o_tr, f_tr, n_tr, len(f), s_tr, np.maximum(sf[:n_tr], 1e-6))
        e_te, _, _ = echelles(o_te, f_te, n_tr, len(f), s_te, np.maximum(sf[n_tr:], 1e-6))
        y_te = y[g_te]
        ligne = dict(epitope=ep,
                     brut=roc_auc_score(y_te, -D_et[:, pos].min(axis=1)))
        for nm in e_tr:
            X = D_et / np.sqrt(np.outer(e_te[nm], e_tr[nm]))
            ligne[nm] = roc_auc_score(y_te, -X[:, pos].min(axis=1))
        res.append(ligne)
        print(f"  {ep:12s} brut {ligne['brut']:.4f}"
              + "".join(f"  {nm[0]}:{ligne[nm]:.4f}" for nm in e_tr), flush=True)
    t = pd.DataFrame(res)
    print(f"\n  {len(t)} epitopes")
    print(f"  {'brut':40s} AUC {t.brut.mean():.4f}")
    out = []
    for nm in [c for c in t.columns if c not in ("epitope", "brut")]:
        d_ = t[nm].mean() - t.brut.mean()
        p = wilcoxon(t.brut, t[nm]).pvalue if len(t) >= 6 else np.nan
        print(f"  {nm:40s} AUC {t[nm].mean():.4f}  delta {d_:+.4f}  "
              f"ameliore {int((t[nm] > t.brut).sum()):2d}/{len(t)}  p = {p:.4g}")
        out.append(dict(corpus="IMMREP22", facteur=1.0, rayon=R, echelle=nm,
                        gain=float(t[nm].mean()), delta=float(d_), bas=np.nan, haut=np.nan,
                        rho_sigma_enrichissement=np.nan, rho_sigma_densite_fond=np.nan))
    t.to_csv(BASE / "tables" / "tour33_immrep.csv", index=False)
    return out


def main():
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    fond = charge_fond()
    R = rayon_du_fond(fond, T, ix)
    out = []
    for nom, fic in (("dextrameres ITRAP", "corpus.csv"), ("VDJdb", "corpus_vdjdb.csv")):
        out += evalue(nom, fic, fond, T, ix, R)
    out += immrep(fond, T, ix, R)
    pd.DataFrame(out).to_csv(BASE / "tables" / "tour33_enrichissement.csv", index=False)


if __name__ == "__main__":
    main()
