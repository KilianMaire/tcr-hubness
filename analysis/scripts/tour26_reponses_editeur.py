"""Tour 26 : trois points souleves par une relecture editoriale, mesures plutot que discutes.

A. LA BORNE DU REGIME NON CONTRAINT ETAIT MAL ATTRIBUEE. Le manuscrit ecrivait que hors contrainte
   germinale « la correction perd, P@1 5,373 -> 4,642 ». Le 4,642 du tour 12 est celui de la
   combinaison A TROIS INGREDIENTS (contacts + alignement + echelle locale), pas de l'echelle
   locale seule ; la meme ligne montre d'ailleurs que RETIRER l'echelle locale de cette
   combinaison la fait tomber a 4,463, donc la correction y aide. Le comportement de l'echelle
   locale SEULE en regime non contraint n'etait mesure nulle part. Il l'est ici.

B. LE GAIN IMMREP22 VIENT-IL DU HUB OU D'UNE CALIBRATION DE SCORE ? En recuperation, le facteur
   de requete s'annule au rang (tour 24). Dans une AUC, non : les scores sont compares ENTRE
   points de test, donc s_te agit comme une normalisation par point de test, ce qui est un
   procede banal et sans rapport avec la hubness. On decompose : cote candidat seul
   (d/sqrt(s_tr)), cote requete seul (d/sqrt(s_te)), et les deux.

C. LES EGALITES AU RANG N'AVAIENT PAS DE SOURCE. Le manuscrit citait 10,17 % contre 0,94 % sans
   qu'aucun log ne les produise. On les recalcule ici, ou on les retire.
"""
import os, sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score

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


def matrice(d):
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    return matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)


def gain(D, pm, don, msk, k):
    idx, v = precision_par_requete(D, pm, don, k=k, masque_paires=msk)
    base = np.empty(len(idx))
    for r, i in enumerate(idx):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[idx], don[idx])])
    g = [v[cle == b].mean() / max(base[cle == b].mean(), 1e-9)
         for b in np.unique(cle) if (cle == b).sum() >= 40]
    return float(np.mean(g)), len(g)


def partie_a():
    print("=== A. echelle locale SEULE, par regime, corpus dextrameres ===")
    d = pd.read_csv(CORPUS / "corpus.csv")
    pm, don = d.pmhc.values, d.donneur.values
    D = matrice(d); Dl = echelle_locale(D, K)
    regimes = {"hors famille stricte": masque_hors_famille_stricte(d.va.values, d.vb.values),
               "toutes paires (meme donneur)": np.ones((len(d), len(d)), bool)}
    out = []
    for nom, msk in regimes.items():
        for k in (1, 10):
            g0, n0 = gain(D, pm, don, msk, k)
            g1, n1 = gain(Dl, pm, don, msk, k)
            print(f"  {nom:30s} P@{k:<3d} ({n0} blocs) TCRdist {g0:.4f} -> echelle locale "
                  f"{g1:.4f}  ({g1-g0:+.4f})", flush=True)
            out.append(dict(partie="A", regime=nom, k=k, blocs=n0, tcrdist=g0, echelle=g1,
                            delta=g1 - g0))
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
        lignes.append(dict(seq_a=da[0], seq_b=db[0],
                           slots_a=json.dumps(da[1]), slots_b=json.dumps(db[1])))
    return np.array(garde), pd.DataFrame(lignes)


def partie_b():
    print("\n=== B. IMMREP22 : d'ou vient le gain, du candidat ou de la requete ? ===")
    epitopes = sorted(p.stem for p in (IMMREP / "true_set").glob("*.txt")
                      if (IMMREP / "training_data" / p.name).exists()
                      and (IMMREP / "test_set" / p.name).exists())
    res = []
    for ep in epitopes:
        tr = lit(IMMREP / "training_data" / f"{ep}.txt")
        te = lit(IMMREP / "test_set" / f"{ep}.txt")
        y = lit(IMMREP / "true_set" / f"{ep}.txt").Label.values
        g_tr, c_tr = cadre(tr); g_te, c_te = cadre(te)
        if len(g_te) < 20 or len(set(y[g_te])) < 2:
            continue
        tout = pd.concat([c_tr, c_te], ignore_index=True)
        Dm = matrice(tout)
        n_tr = len(c_tr)
        pos = np.where(tr.Label.values[g_tr] == 1)[0]
        if len(pos) < K + 1:
            continue
        D_tt = Dm[:n_tr, :n_tr]; D_et = Dm[n_tr:, :n_tr]
        s_tr = np.maximum(np.sort(np.where(np.eye(n_tr, dtype=bool), np.inf, D_tt),
                                  axis=1)[:, K - 1], 1e-6)
        s_te = np.maximum(np.sort(D_et, axis=1)[:, K - 1], 1e-6)
        y_te = y[g_te]
        sc = {"brut": D_et,
              "candidat seul (s_tr)": D_et / np.sqrt(s_tr)[None, :],
              "requete seule (s_te)": D_et / np.sqrt(s_te)[:, None],
              "les deux (echelle locale)": D_et / np.sqrt(np.outer(s_te, s_tr))}
        res.append({"epitope": ep} | {k: roc_auc_score(y_te, -v[:, pos].min(axis=1))
                                      for k, v in sc.items()})
    t = pd.DataFrame(res)
    print(f"  {len(t)} epitopes")
    for c in ("brut", "candidat seul (s_tr)", "requete seule (s_te)", "les deux (echelle locale)"):
        d_ = t[c] - t["brut"]
        print(f"  {c:28s} AUC moyenne {t[c].mean():.4f}  delta {d_.mean():+.4f}  "
              f"ameliore {int((d_ > 0).sum())}/{len(t)}")
    return [dict(partie="B", methode=c, auc=float(t[c].mean()),
                 delta=float((t[c] - t['brut']).mean()),
                 ameliore=int(((t[c] - t['brut']) > 0).sum()), n=len(t))
            for c in t.columns if c != "epitope"]


def partie_c():
    print("\n=== C. egalites au rang 10, corpus dextrameres ===")
    d = pd.read_csv(CORPUS / "corpus.csv")
    pm, don = d.pmhc.values, d.donneur.values
    msk = masque_hors_famille_stricte(d.va.values, d.vb.values)
    D = matrice(d); Dl = echelle_locale(D, K)
    out = []
    for nom, X in (("TCRdist", D), ("echelle locale", Dl)):
        n_ex, n_tot = 0, 0
        for g in np.unique(don):
            idx = np.where(don == g)[0]
            if len(idx) < 3:
                continue
            sub = X[np.ix_(idx, idx)].copy()
            ok = msk[np.ix_(idx, idx)].copy(); np.fill_diagonal(ok, False)
            sub = np.where(ok, sub, np.inf)
            for i in range(len(idx)):
                v = np.sort(sub[i][np.isfinite(sub[i])])
                if len(v) < 11:
                    continue
                n_tot += 1
                n_ex += int(v[9] == v[10])       # dixieme et onzieme candidats a egalite
        print(f"  {nom:16s} {100*n_ex/max(n_tot,1):.2f} % des {n_tot} requetes ont leur dixieme "
              f"et onzieme candidats a egalite")
        out.append(dict(partie="C", methode=nom, requetes=n_tot, egalites=n_ex,
                        part=100 * n_ex / max(n_tot, 1)))
    chg = int((pm[1:] != pm[:-1]).sum())
    print(f"  l'ordre des lignes du corpus change de pMHC {chg} fois sur {len(pm)}, "
          f"il n'est donc pas trie par etiquette")
    return out


def main():
    lignes = partie_a() + partie_b() + partie_c()
    pd.DataFrame(lignes).to_csv(BASE / "tables" / "tour26_reponses_editeur.csv", index=False)


if __name__ == "__main__":
    main()
