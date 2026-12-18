"""Tour 1 : la reference. TCRdist reel, et notre reimplementation en cadre IMGT sur les acides
amines. Si les deux se comportent pareil, le cadre est valide et la seule variable restante
sera l'alphabet."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ICI = Path(__file__).resolve()
sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires  # noqa: E402
from evaluation import precision_at_k, masque_germline                    # noqa: E402

BASE = ICI.parents[1]


def tcrdist_reel(d):
    from tcrdist.repertoire import TCRrep
    x = pd.DataFrame({
        "cdr3_a_aa": d.cdr3_a, "v_a_gene": d.va + "*01", "j_a_gene": d.ja + "*01",
        "cdr3_b_aa": d.cdr3_b, "v_b_gene": d.vb + "*01", "j_b_gene": d.jb + "*01",
        "count": 1})
    tr = TCRrep(cell_df=x, organism="human", chains=["alpha", "beta"],
                deduplicate=False, compute_distances=False)
    tr.compute_distances()
    return (tr.pw_alpha + tr.pw_beta).astype(np.float32)


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    print(f"{len(d)} clonotypes, {d.pmhc.nunique()} pMHC, {d.donneur.nunique()} donneurs")
    va, vb, pm, don = (d.va.values, d.vb.values, d.pmhc.values, d.donneur.values)
    mg = masque_germline(va, vb)
    print(f"paires a germline partagee : {int(mg.sum() - len(d)):,} sur "
          f"{len(d)*(len(d)-1):,}")

    M, lettres, fond = lit_blosum()
    D, ix = table_distance(M, lettres, fond)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    print(f"emplacements retenus : alpha {Ea.shape[1]}, beta {Eb.shape[1]}")
    Daa = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
    np.save(BASE / "D_aa_imgt.npy", Daa)

    Dtc = tcrdist_reel(d)
    np.save(BASE / "D_tcrdist.npy", Dtc)
    iu = np.triu_indices(len(d), 1)
    from scipy.stats import spearmanr
    ech = np.random.default_rng(0).choice(len(iu[0]), 400_000, replace=False)
    rho = spearmanr(Daa[iu[0][ech], iu[1][ech]], Dtc[iu[0][ech], iu[1][ech]]).statistic
    print(f"Spearman(cadre IMGT AA, TCRdist reel) = {rho:.3f}")

    lignes = []
    for nom, Dm in (("TCRdist (tcrdist3)", Dtc), ("cadre IMGT / BLOSUM62", Daa)):
        for regime, msk in (("ouvert", None), ("germline controlee", mg)):
            r = precision_at_k(Dm, pm, don, masque_paires=msk)
            r.update(methode=nom, regime=regime)
            lignes.append(r)
            print(f"{nom:24s} | {regime:19s} | n={r['n_requetes']:5d} "
                  f"base={r['taux_de_base']:.4f} P@1={r['P@1']:.4f} P@10={r['P@10']:.4f} "
                  f"gain@10={r['gain@10']:.2f}")
    pd.DataFrame(lignes).to_csv(BASE / "tour1_aa.csv", index=False)


if __name__ == "__main__":
    main()
