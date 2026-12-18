"""Tour 33b : le rapport des rayons echoue-t-il parce que l'enrichissement n'est pas la bonne
operation, ou simplement parce qu'un rapport de deux quantites correlees n'est plus que du bruit ?

C'est la seule objection serieuse au resultat du tour 33, et elle attaque notre conclusion, pas
celle de l'adversaire. Si log s_corpus et log s_fond sont tres correles, leur rapport est presque
constant et son echec ne prouve rien sur l'enrichissement : il prouve juste qu'on a divise un
signal par lui-meme.

On mesure donc directement combien de variance survit au rapport, et on la compare a celle des
deux composantes. On rapporte aussi la part de log s_corpus que log s_fond explique a lui seul.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from tour29_fond_externe import charge_fond                                 # noqa: E402
from tour33_enrichissement import kieme_et_comptes, K                       # noqa: E402
BASE = ICI.parents[1]
CORPUS = Path(os.environ.get("CORPUS_DIR", BASE))


def main():
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    fond = charge_fond()
    out = []
    for nom, fic in (("dextrameres ITRAP", "corpus.csv"), ("VDJdb", "corpus_vdjdb.csv")):
        d = pd.read_csv(CORPUS / fic)
        f = fond[~fond.cle.isin(set(d.cdr3_a + "|" + d.cdr3_b))].reset_index(drop=True)
        Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
        D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
        Dm = np.where(np.eye(len(d), dtype=bool), np.inf, D)
        sc = np.maximum(np.sort(Dm, axis=1)[:, K - 1], 1e-6)
        sf, _ = kieme_et_comptes(d, f, T, ix, ())
        lc, lf = np.log(sc), np.log(sf)
        lr = lc - lf
        rho = spearmanr(lc, lf).statistic
        r2 = pearsonr(lc, lf).statistic ** 2
        print(f"\n########## {nom} : {len(d)} recepteurs ##########")
        print(f"  Spearman(log s_corpus, log s_fond) = {rho:+.3f} ; R2 de Pearson = {r2:.3f}")
        print(f"  ecart-type  log s_corpus {lc.std():.4f} | log s_fond {lf.std():.4f} | "
              f"log du RAPPORT {lr.std():.4f}")
        print(f"  variance du rapport rapportee a celle de log s_corpus : "
              f"{lr.var()/lc.var():.3f}")
        print(f"  Spearman(log rapport, log s_corpus) = "
              f"{spearmanr(lr, lc).statistic:+.3f} ; (log rapport, log s_fond) = "
              f"{spearmanr(lr, lf).statistic:+.3f}")
        out.append(dict(corpus=nom, n=len(d), rho_sc_sf=rho, r2=r2, sd_sc=lc.std(),
                        sd_sf=lf.std(), sd_rapport=lr.std(), var_relative=lr.var()/lc.var()))
    pd.DataFrame(out).to_csv(BASE / "tables" / "tour33b_decomposition.csv", index=False)


if __name__ == "__main__":
    main()
