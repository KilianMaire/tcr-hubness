"""Tour 20 : la hubness est-elle un defaut de TCRdist, ou de la recherche de similarite TCR ?

C'est la question qui decide de la PORTEE de l'affirmation. Si seule TCRdist en souffre, on
corrige un outil. Si toutes les distances en souffrent, c'est une propriete de l'espace des
recepteurs et l'enonce est bien plus fort.

On teste six distances de familles differentes, et pour chacune : le gain macro avant et apres
mise a l'echelle locale, et l'asymetrie du nombre d'occurrences avant et apres.

Repond aussi a la question qu'un relecteur posera sur tcrBLOSUM (Postovskaya 2024, matrices de
substitution propres aux CDR3) : si changer la MATRICE suffisait a supprimer les hubs, notre
correction serait redondante. On balaie donc BLOSUM62, BLOSUM45, PAM70 et l'identite.
"""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import skew

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                    # noqa: E402
from tour5_representation import dist_cdr3_alignement, sans_cdr3           # noqa: E402
from tour7_poids_structuraux import encode_tout                            # noqa: E402
from tour19_quest_ce_qu_un_hub import occurrences, prepare                 # noqa: E402
BASE = ICI.parents[1]
NBOOT = 3000


def matrice_nommee(nom):
    from Bio.Align import substitution_matrices
    B = substitution_matrices.load(nom)
    lettres = [c for c in B.alphabet if c.isalpha() and c not in "BZXJUO*"]
    f = dict(zip("ARNDCQEGHILKMFPSTWYV", [
        .074, .052, .045, .054, .025, .034, .054, .074, .026, .068,
        .099, .058, .025, .047, .039, .057, .051, .013, .032, .073]))
    return ({(a, b): float(B[a, b]) for a in lettres for b in lettres}, lettres,
            {c: f.get(c, .05) for c in lettres})


def identite():
    lettres = list("ARNDCQEGHILKMFPSTWYV")
    return ({(a, b): (1.0 if a == b else 0.0) for a in lettres for b in lettres},
            lettres, {c: 0.05 for c in lettres})


def kmer_cosinus(seqs, k=3):
    """Distance cosinus sur les profils de 3-mers du CDR3, dans l'esprit de TCRMatch."""
    from collections import Counter
    vocab = {}
    profs = []
    for s in seqs:
        c = Counter(s[i:i + k] for i in range(len(s) - k + 1))
        for m in c:
            vocab.setdefault(m, len(vocab))
        profs.append(c)
    X = np.zeros((len(seqs), len(vocab)), dtype=np.float32)
    for r, c in enumerate(profs):
        for m, n in c.items():
            X[r, vocab[m]] = n
    X /= np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-9)
    return (1.0 - X @ X.T).astype(np.float32)


def analyse(nom, fichier, avec_tcrdist3=False):
    d = pd.read_csv(fichier)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    print(f"\n########## {nom} : {len(d)} clonotypes ##########", flush=True)

    jeux = {}
    for lab, (M, L, F) in (("cadre IMGT / BLOSUM62 (= TCRdist)", lit_blosum()),
                           ("cadre IMGT / BLOSUM45", matrice_nommee("BLOSUM45")),
                           ("cadre IMGT / PAM70", matrice_nommee("PAM70")),
                           ("cadre IMGT / identite", identite())):
        D, ix = table_distance(M, L, F)
        Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
        Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
        jeux[lab] = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    jeux["CDR3 seuls, Levenshtein"] = (dist_cdr3_alignement(d.cdr3_a.tolist())
                                       + dist_cdr3_alignement(d.cdr3_b.tolist()))
    jeux["CDR3 seuls, cosinus de 3-mers"] = (kmer_cosinus(d.cdr3_a.tolist())
                                             + kmer_cosinus(d.cdr3_b.tolist()))
    prof = pd.read_csv(BASE / "profil_contacts.csv")
    freq = {(r.chaine, int(r.imgt)): r.frequence for r in prof.itertuples()}
    Ta, sa = encode_tout(d, "a", ix); Tb, sb = encode_tout(d, "b", ix)
    pa = np.array([freq.get(("A", p), 0.0) for p, _ in sa], dtype=np.float32)
    pb = np.array([freq.get(("B", p), 0.0) for p, _ in sb], dtype=np.float32)
    jeux["poids de contact"] = matrice_paires(Ta, pa, D) + matrice_paires(Tb, pb, D)
    if avec_tcrdist3 and (BASE / "D_tcrdist.npy").exists():
        jeux["tcrdist3 (implementation officielle)"] = np.load(BASE / "D_tcrdist.npy")

    idx0, _, base = prepare(next(iter(jeux.values())), pm, don, msk)
    cle = np.array([f"{a}|{c}" for a, c in zip(pm[idx0], don[idx0])])
    blocs = {x: np.where(cle == x)[0] for x in np.unique(cle) if (cle == x).sum() >= 40}
    rng = np.random.default_rng(20260825)
    tir = {b: rng.integers(0, len(i), (NBOOT, len(i))) for b, i in blocs.items()}
    gm = lambda v: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                  for i in blocs.values()]))
    bo = lambda v: np.array([np.mean([v[i[tir[b][t]]].mean()
                                      / max(base[i[tir[b][t]]].mean(), 1e-9)
                                      for b, i in blocs.items()]) for t in range(NBOOT)])
    print(f"  {len(blocs)} blocs")
    lignes = []
    for lab, X in jeux.items():
        idx, v0, _ = prepare(X, pm, don, msk)
        Xl = echelle_locale(X)
        idx2, v1, _ = prepare(Xl, pm, don, msk)
        if not (idx == idx0).all() or not (idx2 == idx0).all():
            print(f"  {lab}: requetes non alignees, saute"); continue
        dd = bo(v1) - bo(v0); lo, hi = np.percentile(dd, [2.5, 97.5])
        s0, s1 = skew(occurrences(X, 10)), skew(occurrences(Xl, 10))
        print(f"  {lab:38s} {gm(v0):.4f} -> {gm(v1):.4f} "
              f"delta {gm(v1)-gm(v0):+.4f} [{lo:+.4f};{hi:+.4f}] | "
              f"asymetrie {s0:+.2f} -> {s1:+.2f}"
              + ("  *" if lo > 0 else ""), flush=True)
        lignes.append(dict(corpus=nom, distance=lab, gain=gm(v0), gain_echelle=gm(v1),
                           delta=gm(v1) - gm(v0), ic_bas=lo, ic_haut=hi,
                           asym=s0, asym_echelle=s1))
    return lignes


if __name__ == "__main__":
    out = analyse("dextrameres ITRAP", BASE / "corpus.csv", avec_tcrdist3=True)
    out += analyse("VDJdb", BASE / "corpus_vdjdb.csv")
    pd.DataFrame(out).to_csv(BASE / "tour20_generique.csv", index=False)
    print("\n(* = IC apparie excluant zero)")
