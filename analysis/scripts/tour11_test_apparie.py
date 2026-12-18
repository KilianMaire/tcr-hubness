"""Tour 11 : le gain macro du tour 10 doit etre teste APPARIE, sinon les intervalles se
chevauchent et ne decident rien.

Trois questions, dans cet ordre :
  1. la difference de gain macro entre une methode et TCRdist exclut-elle zero, sur les MEMES
     requetes et les MEMES tirages bootstrap ?
  2. le resultat tient-il si l'on retire n'importe lequel des dix blocs (un seul bloc peut
     porter une moyenne sur dix) ?
  3. la mise a l'echelle locale depend-elle de son unique reglage k ? Il vaut 20 par defaut et
     n'a pas ete choisi ; on balaie de 5 a 100 pour le dire.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, encode, matrice_paires   # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                    # noqa: E402
from tour5_representation import dist_cdr3_alignement, sans_cdr3           # noqa: E402
from tour7_poids_structuraux import encode_tout                            # noqa: E402
BASE = ICI.parents[1]
NBOOT = 4000


def prepare(D, pm, don, msk):
    """Rend (cle de bloc, precision par requete, taux de base par requete)."""
    idx, v = precision_par_requete(D, pm, don, masque_paires=msk)
    base = np.empty(len(idx))
    for r, i in enumerate(idx):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    return idx, v, base


def macro(v, base, cle, blocs, retire=None):
    g = []
    for b in blocs:
        if b == retire:
            continue
        m = cle == b
        g.append(v[m].mean() / max(base[m].mean(), 1e-9))
    return float(np.mean(g))


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D_ref = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
    ga = sans_cdr3(d, ix, D, "a"); gb = sans_cdr3(d, ix, D, "b")
    la = dist_cdr3_alignement(d.cdr3_a.tolist()); lb = dist_cdr3_alignement(d.cdr3_b.tolist())
    D_ali = ga + gb + 39.0 * (la + lb)
    prof = pd.read_csv(BASE / "profil_contacts.csv")
    freq = {(r.chaine, int(r.imgt)): r.frequence for r in prof.itertuples()}
    Ta, sa = encode_tout(d, "a", ix); Tb, sb = encode_tout(d, "b", ix)
    pa = np.array([freq.get(("A", p), 0.0) for p, _ in sa], dtype=np.float32)
    pb = np.array([freq.get(("B", p), 0.0) for p, _ in sb], dtype=np.float32)
    D_con = matrice_paires(Ta, pa, D) + matrice_paires(Tb, pb, D)

    cand = {"CDR3 aligne": D_ali,
            "echelle locale (k=20)": echelle_locale(D_ref),
            "CDR3 aligne + echelle locale": echelle_locale(D_ali),
            "poids de contact": D_con,
            "contact + aligne + echelle": echelle_locale(D_con + 39.0 * (la + lb))}
    idx0, v0, base0 = prepare(D_ref, pm, don, msk)
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[idx0], don[idx0])])
    blocs = [b for b in np.unique(cle) if (cle == b).sum() >= 40]
    par_bloc = {b: np.where(cle == b)[0] for b in blocs}
    rng = np.random.default_rng(20260825)
    tirages = {b: rng.integers(0, len(i), (NBOOT, len(i))) for b, i in par_bloc.items()}

    def boot(v, base):
        out = np.empty(NBOOT)
        for t in range(NBOOT):
            g = []
            for b, i in par_bloc.items():
                s = i[tirages[b][t]]
                g.append(v[s].mean() / max(base[s].mean(), 1e-9))
            out[t] = np.mean(g)
        return out

    b0 = boot(v0, base0)
    g0 = macro(v0, base0, cle, blocs)
    print(f"{'TCRdist (reference)':30s} gain macro {g0:.4f}")
    lignes = []
    for nom, Dm in cand.items():
        idx, v, base = prepare(Dm, pm, don, msk)
        assert (idx == idx0).all()
        g = macro(v, base, cle, blocs)
        diff = boot(v, base) - b0
        lo, hi = np.percentile(diff, [2.5, 97.5])
        # retrait d'un bloc a la fois
        lo_o = min(macro(v, base, cle, blocs, b) - macro(v0, base0, cle, blocs, b) for b in blocs)
        hi_o = max(macro(v, base, cle, blocs, b) - macro(v0, base0, cle, blocs, b) for b in blocs)
        et = "  <-- IC exclut zero" if lo > 0 else ""
        print(f"{nom:30s} gain macro {g:.4f} delta {g-g0:+.4f} [{lo:+.4f};{hi:+.4f}] "
              f"| un bloc retire : delta de {lo_o:+.4f} a {hi_o:+.4f}{et}", flush=True)
        lignes.append(dict(methode=nom, gain_macro=g, delta=g - g0, ic_bas=lo, ic_haut=hi,
                           delta_min_bloc_retire=lo_o, delta_max_bloc_retire=hi_o))

    print("\nsensibilite au reglage k de l'echelle locale (aucun k n'a ete choisi) :")
    for k in (5, 10, 20, 40, 60, 100):
        idx, v, base = prepare(echelle_locale(D_ali, k=k), pm, don, msk)
        print(f"  k={k:<4} gain macro (aligne + echelle) {macro(v, base, cle, blocs):.4f}")
    pd.DataFrame(lignes).to_csv(BASE / "tour11_test_apparie.csv", index=False)


if __name__ == "__main__":
    main()
