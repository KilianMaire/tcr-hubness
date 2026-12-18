"""Tour 30 : de quel repertoire de fond le resultat depend-il ?

Le tour 29 a montre que l'echelle peut se lire sur un repertoire de fond externe plutot que sur le
corpus, ce qui rend la correction inductive et deployable. Il laissait une limite ecrite noir sur
blanc : UN SEUL FOND avait ete essaye. Si le gain dependait du fond choisi, la methode ne serait pas
deployable du tout, puisqu'un utilisateur n'aurait aucun moyen de savoir quel fond prendre.

On fait donc varier le fond selon quatre axes, du plus benin au plus hostile.

  DONNEUR    les douze donneurs du jeu de controle, pris un par un. Si le gain varie fortement d'un
             donneur a l'autre, le fond doit etre gros ou apparie, ce qui serait une contrainte.
  TAILLE     de 250 a 14 963 recepteurs, deux tirages par taille. Dit combien de recepteurs il faut
             reunir pour que la correction soit utilisable.
  ORIGINE    un fond SYNTHETIQUE engendre par OLGA, c'est-a-dire le modele de recombinaison V(D)J
             AVANT toute selection thymique : ni donneur, ni maladie, ni selection. C'est le test
             le plus interessant, parce qu'un tel fond se fabrique en une minute sur n'importe
             quelle machine, sans donnee humaine et sans question de consentement.
  HOSTILITE  deux temoins qui doivent echouer ou se degrader s'ils mesurent quelque chose : un fond
             aux chaines alpha et beta REAPPARIEES au hasard, qui garde les marges et detruit
             l'appariement ; et un fond ENRICHI en specificite (le corpus McPAS), qui viole
             l'hypothese meme d'un repertoire non enrichi.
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
from evaluation import masque_hors_famille_stricte, precision_par_requete   # noqa: E402
from tour29_fond_externe import sigma_externe, charge_fond, lit, cadre      # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
IMMREP = Path(os.environ.get("IMMREP", ICI.parents[2] / "data" / "IMMREP"))
K = 20
NBOOT = 2000


def encadre(df, cdr3a, va, ja, cdr3b, vb, jb):
    """Passe un tableau quelconque de recepteurs apparies dans le cadre IMGT."""
    lignes = []
    for r in df.itertuples():
        a = domaine(getattr(r, cdr3a), getattr(r, va), getattr(r, ja), "A")
        b = domaine(getattr(r, cdr3b), getattr(r, vb), getattr(r, jb), "B")
        if a is None or b is None:
            continue
        lignes.append(dict(cle=f"{getattr(r, cdr3a)}|{getattr(r, cdr3b)}",
                           seq_a=a[0], seq_b=b[0],
                           slots_a=json.dumps(a[1]), slots_b=json.dumps(b[1])))
    return pd.DataFrame(lignes)


def fond_olga(n=15000, graine=20260825):
    """Fond SYNTHETIQUE : recombinaison V(D)J avant selection, chaines tirees independamment."""
    import olga.load_model as lm, olga.sequence_generation as sg
    rac = Path(lm.__file__).parent / "default_models"
    out = {}
    for chaine, dossier, vj in (("A", "human_T_alpha", True), ("B", "human_T_beta", False)):
        d = rac / dossier
        gd = (lm.GenomicDataVJ() if vj else lm.GenomicDataVDJ())
        gd.load_igor_genomic_data(str(d / "model_params.txt"),
                                  str(d / "V_gene_CDR3_anchors.csv"),
                                  str(d / "J_gene_CDR3_anchors.csv"))
        gm = (lm.GenerativeModelVJ() if vj else lm.GenerativeModelVDJ())
        gm.load_and_process_igor_model(str(d / "model_marginals.txt"))
        g = (sg.SequenceGenerationVJ(gm, gd) if vj else sg.SequenceGenerationVDJ(gm, gd))
        np.random.seed(graine + (0 if vj else 1))
        cdr3, V, J = [], [], []
        while len(cdr3) < n:
            s = g.gen_rnd_prod_CDR3()
            cdr3.append(s[1])
            V.append(gd.genV[s[2]][0].split("*")[0])
            J.append(gd.genJ[s[3]][0].split("*")[0])
        out[chaine] = (cdr3, V, J)
    df = pd.DataFrame(dict(ca=out["A"][0], va=out["A"][1], ja=out["A"][2],
                           cb=out["B"][0], vb=out["B"][1], jb=out["B"][2]))
    f = encadre(df, "ca", "va", "ja", "cb", "vb", "jb")
    print(f"fond OLGA synthetique : {len(df)} paires engendrees, {len(f)} en cadre IMGT")
    return f


def fond_par_donneur():
    """Les douze fichiers de controle, gardes separes."""
    o = {}
    for f in sorted(glob.glob(str(IMMREP / "negativeData_controls" / "*.tsv"))):
        d = pd.read_csv(f, sep="\t")
        if not {"TRAV", "TRAJ", "TRA_CDR3", "TRBV", "TRBJ", "TRB_CDR3"} <= set(d.columns):
            continue
        for c in ("TRAV", "TRAJ", "TRBV", "TRBJ"):
            d[c] = d[c].astype(str).str.split("*").str[0]
        d = d.drop_duplicates(subset=["TRA_CDR3", "TRB_CDR3"])
        o[Path(f).stem.replace("TCR_", "").replace("_memCD8", "").replace("-memCD8", "")] = \
            encadre(d, "TRA_CDR3", "TRAV", "TRAJ", "TRB_CDR3", "TRBV", "TRBJ")
    return o


def prepare_corpus(fichier, T, ix):
    d = pd.read_csv(CORPUS / fichier)
    pm, don = d.pmhc.values, d.donneur.values
    msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    idx0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
    base = np.empty(len(idx0))
    for r, i in enumerate(idx0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    k_ = np.array([f"{a}|{b}" for a, b in zip(pm[idx0], don[idx0])])
    bl = [np.where(k_ == b)[0] for b in np.unique(k_) if (k_ == b).sum() >= 40]
    return d, pm, don, msk, D, v0, base, bl


def delta(etat, fond, T, ix):
    d, pm, don, msk, D, v0, base, bl = etat
    f = fond[~fond.cle.isin(set(d.cdr3_a + "|" + d.cdr3_b))]
    s = sigma_externe(d, f, T, ix)
    _, v = precision_par_requete(D / np.sqrt(np.outer(s, s)), pm, don, masque_paires=msk)
    gm = lambda vv, blocs: float(np.mean([vv[i].mean() / max(base[i].mean(), 1e-9)
                                          for i in blocs]))
    dd = gm(v, bl) - gm(v0, bl)
    rng = np.random.default_rng(20260825)
    h = np.empty(NBOOT)
    for t in range(NBOOT):
        ch = rng.integers(0, len(bl), len(bl))
        tir = [bl[c][rng.integers(0, len(bl[c]), len(bl[c]))] for c in ch]
        h[t] = gm(v, tir) - gm(v0, tir)
    lo, hi = np.percentile(h, [2.5, 97.5])
    return dd, lo, hi, len(f)


def auc_immrep(fond, T, ix):
    eps = sorted(p.stem for p in (IMMREP / "true_set").glob("*.txt")
                 if (IMMREP / "training_data" / p.name).exists()
                 and (IMMREP / "test_set" / p.name).exists())
    a0s, a1s = [], []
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
        f = fond[~fond.cle.isin(set(c_tr.cle) | set(c_te.cle))]
        tout = pd.concat([c_tr, c_te], ignore_index=True)
        Ea, wa, _ = encode(tout, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(tout, "seq_b", "slots_b", ix)
        Dm = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
        n_tr = len(c_tr); D_et = Dm[n_tr:, :n_tr]
        s = sigma_externe(tout, f, T, ix)
        y_te = y[g_te]
        a0s.append(roc_auc_score(y_te, -D_et[:, pos].min(axis=1)))
        a1s.append(roc_auc_score(y_te, -(D_et / np.sqrt(np.outer(s[n_tr:], s[:n_tr])))
                                 [:, pos].min(axis=1)))
    a0, a1 = np.array(a0s), np.array(a1s)
    return a1.mean(), a1.mean() - a0.mean(), int((a1 > a0).sum()), len(a1), \
        float(wilcoxon(a0, a1).pvalue)


def main():
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    complet = charge_fond()
    rng = np.random.default_rng(20260825)

    fonds = {"controles, complet (14 963)": complet}
    for n in (250, 500, 1000, 2000, 5000):
        for g in (0, 1):
            i = rng.permutation(len(complet))[:n]
            fonds[f"controles, {n} tires (tirage {g+1})"] = complet.iloc[i].reset_index(drop=True)
    par_d = fond_par_donneur()
    for k, v in par_d.items():
        fonds[f"un seul donneur, {k} ({len(v)})"] = v
    olga = fond_olga()
    fonds["OLGA synthetique, avant selection"] = olga
    melange = complet.copy()
    p = rng.permutation(len(melange))
    melange[["seq_b", "slots_b"]] = complet[["seq_b", "slots_b"]].values[p]
    melange["cle"] = melange.cle + "|remelange"
    fonds["TEMOIN chaines reappariees au hasard"] = melange
    mc = pd.read_csv(CORPUS / "corpus_mcpas.csv")
    fonds["TEMOIN fond ENRICHI (McPAS, 543)"] = pd.DataFrame(
        dict(cle=mc.cdr3_a + "|" + mc.cdr3_b, seq_a=mc.seq_a, seq_b=mc.seq_b,
             slots_a=mc.slots_a, slots_b=mc.slots_b))

    etats = {n: prepare_corpus(f, T, ix)
             for n, f in (("dextrameres", "corpus.csv"), ("VDJdb", "corpus_vdjdb.csv"))}
    print(f"\n{'fond':44s} {'dextrameres':>26s} {'VDJdb':>26s}")
    out = []
    for nom, f in fonds.items():
        cols = []
        for c, e in etats.items():
            dd, lo, hi, nf = delta(e, f, T, ix)
            cols.append(f"{dd:+.4f} [{lo:+.4f};{hi:+.4f}]")
            out.append(dict(fond=nom, n_fond=nf, corpus=c, delta=dd, bas=lo, haut=hi))
        print(f"{nom:44s} {cols[0]:>26s} {cols[1]:>26s}", flush=True)

    print("\nIMMREP22, AUC moyenne avec sigma tire de chaque fond (brut = 0,8091) :")
    for nom in ("controles, complet (14 963)", "OLGA synthetique, avant selection",
                "controles, 1000 tires (tirage 1)", "TEMOIN chaines reappariees au hasard",
                "TEMOIN fond ENRICHI (McPAS, 543)"):
        a, d_, am, n, pv = auc_immrep(fonds[nom], T, ix)
        print(f"  {nom:44s} {a:.4f}  ({d_:+.4f})  {am}/{n}  p = {pv:.4g}", flush=True)
        out.append(dict(fond=nom, n_fond=len(fonds[nom]), corpus="IMMREP22", delta=d_,
                        bas=np.nan, haut=np.nan, auc=a, ameliore=am, p=pv))
    pd.DataFrame(out).to_csv(BASE / "tables" / "tour30_fonds_multiples.csv", index=False)


if __name__ == "__main__":
    main()
