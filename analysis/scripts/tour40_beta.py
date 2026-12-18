"""Tour 40 : la limitation 4 tient-elle pour les autres corrections, ou seulement pour l'echelle locale ?

Protocole fige avant calcul dans analysis/PREENREGISTREMENT_tour40.md. EXPLORATOIRE : IMMREP25 a
ete consomme au tour 39, aucune cellule positive d'ici ne pourra etre confirmee hors echantillon.

La lecture principale est la beta DEDUPLIQUEE, seule lecture interpretable selon le tour 34, dont
la fonction de deduplication est reutilisee telle quelle. Un controle d'effectifs contre le tour 34
garde-fou le tout.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires        # noqa: E402
from evaluation import famille, precision_par_requete, echelle_locale           # noqa: E402
from tour24_alternatives import nicdm, proximite_mutuelle, echelle_globale      # noqa: E402
from tour29_fond_externe import charge_fond, PAQUET                             # noqa: E402
from tour34_beta_seule import sans_doublons_beta                                # noqa: E402
from tour37_regimes import holm                                                 # noqa: E402
from tour38_plafond import compare, ligne                                       # noqa: E402

BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))
ATTENDU = {"dextrameres ITRAP": 3851, "VDJdb": 8994, "McPAS-TCR": 480}


def sigma_externe_beta(corpus, fond, T, ix, k=20):
    """Distance de chaque point du corpus a son k-ieme voisin dans le fond, SUR LA BETA SEULE.

    Copie de sigma_externe (tour 29) restreinte a la chaine b : on ne touche pas au tour 29, qui
    est verifie et dont d'autres rounds dependent.
    """
    tout = pd.concat([corpus[["seq_b", "slots_b"]], fond[["seq_b", "slots_b"]]], ignore_index=True)
    n = len(corpus)
    E, w, _ = encode(tout, "seq_b", "slots_b", ix)
    Dxx = np.ones((T.shape[0] + 1, T.shape[1] + 1), dtype=np.float32)
    Dxx[:-1, :-1] = T; Dxx[-1, -1] = 0.0
    Ex = np.where(E < 0, T.shape[0], E).astype(np.int32)
    s = np.empty(n, dtype=np.float64)
    for d0 in range(0, n, PAQUET):
        d1 = min(d0 + PAQUET, n)
        bloc = np.zeros((d1 - d0, len(tout) - n), dtype=np.float32)
        for c in range(Ex.shape[1]):
            bloc += w[c] * Dxx[Ex[d0:d1, c][:, None], Ex[n:, c][None, :]]
        s[d0:d1] = np.partition(bloc, k - 1, axis=1)[:, k - 1]
    return np.maximum(s, 1e-6)


def candidates(D, s_ext):
    return [("C1 echelle locale k=20", echelle_locale(D, 20)),
            ("C2 NICDM k=20", nicdm(D, 20)),
            ("C3 proximite mutuelle", proximite_mutuelle(D)),
            ("C4 echelle globale", echelle_globale(D)),
            ("C7 echelle du fond externe", D / np.sqrt(s_ext)[None, :]),
            ("C6 echelle locale k=5", echelle_locale(D, 5)),
            ("C6 echelle locale k=50", echelle_locale(D, 50)),
            ("C6 echelle locale k=100", echelle_locale(D, 100))]


def bras(nom, lecture, jeu, T, ix, fond, seuil_n, out):
    pm, don, fb = jeu.pmhc.values, jeu.donneur.values, famille(jeu.vb.values)
    E, w, _ = encode(jeu, "seq_b", "slots_b", ix)
    D = matrice_paires(E, w, T)
    f_ext = fond[~fond.cle.isin(set(jeu.cdr3_a + "|" + jeu.cdr3_b))]
    s_ext = sigma_externe_beta(jeu, f_ext, T, ix)
    cands = candidates(D, s_ext)
    for rn, msk in (("R1beta famille V beta differente", fb[:, None] != fb[None, :]),
                    ("R3beta toutes paires, meme donneur", np.ones((len(jeu),) * 2, bool))):
        i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
        lignes = []
        for et, Dc in cands:
            ic, vc = precision_par_requete(Dc, pm, don, masque_paires=msk)
            r = compare(i0, v0, ic, vc, pm, don, msk, seuil_n)
            if r is not None:
                lignes.append((et, r))
        if not lignes:
            print(f"    --- {lecture} / {rn} : aucune cellule evaluable ---", flush=True)
            continue
        for (et, r), pa in zip(lignes, holm([r["p"] for _, r in lignes])):
            r["p_holm"] = pa
        print(f"    --- {lecture} / {rn} : {lignes[0][1]['blocs']} blocs, "
              f"TCRdist beta {lignes[0][1]['ref']:.4f} ---", flush=True)
        for et, r in lignes:
            ligne(nom, f"{lecture} | {rn}", et, r, out)


def evalue(nom, fichier, T, ix, fond, seuil_n=40):
    d = pd.read_csv(CORPUS / fichier)
    print(f"\n########## {nom} : {len(d)} recepteurs ##########", flush=True)
    dd = sans_doublons_beta(d)
    assert len(dd) == ATTENDU[nom], f"deduplication {len(dd)}, tour 34 dit {ATTENDU[nom]}"
    print(f"  controle tour 34 : {len(dd)} betas uniques, conforme", flush=True)
    out = []
    bras(nom, "BETA dedupliquee", dd, T, ix, fond, seuil_n, out)
    bras(nom, "BETA brute", d, T, ix, fond, seuil_n, out)
    return out


def main():
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    fond = charge_fond()
    o = evalue("dextrameres ITRAP", "corpus.csv", T, ix, fond)
    o += evalue("VDJdb", "corpus_vdjdb.csv", T, ix, fond)
    o += evalue("McPAS-TCR", "corpus_mcpas.csv", T, ix, fond, seuil_n=30)
    t = pd.DataFrame(o)
    t.to_csv(BASE / "tables" / "tour40_beta.csv", index=False)
    print("\n=== regle pre-enregistree : une candidate fait tomber la limitation 4 seulement si "
          "elle passe sur dextrameres ET VDJdb, beta dedupliquee, R1beta ===")
    cle = t.regime.str.startswith("BETA dedupliquee | R1beta")
    for c in sorted(t.variante.unique()):
        s = t[cle & (t.variante == c)]
        gag = set(s[(s.bas > 0) & (s.p_holm < 0.05)].corpus)
        print(f"  {c:28s} passe sur : {sorted(gag) if gag else 'aucun corpus'}"
              + ("   <== LIMITATION 4 TOMBE" if {"dextrameres ITRAP", "VDJdb"} <= gag else ""))


if __name__ == "__main__":
    main()
