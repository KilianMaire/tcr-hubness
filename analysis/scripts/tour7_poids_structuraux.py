"""Tour 7 : la pondaration vient des complexes resolus, pas du banc.

Poids d'une position IMGT = frequence a laquelle elle touche le peptide dans les complexes
TCR-pMHC de TCR3d (tour 6). Rien n'est ajuste sur le corpus dextramere, donc il n'y a pas de
sur-ajustement possible : le meme vecteur de poids servirait sur n'importe quel corpus.

Quatre variantes, toutes declarees, toutes rapportees. La variante PRINCIPALE est la frequence
brute ; les exposants sont montres pour dire si le resultat tient a un reglage.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from distances import lit_blosum, table_distance, matrice_paires, REGIONS  # noqa: E402
import distances as dm                                                     # noqa: E402
from evaluation import (precision_at_k, masque_hors_famille_stricte,
                        precision_par_requete, bootstrap_apparie)          # noqa: E402
BASE = ICI.parents[1]


def encode_tout(d, chaine, ix):
    """Comme encode, mais SANS restriction de region : toutes les positions IMGT du domaine.

    C'est necessaire ici parce que le profil de contacts peut designer des positions qui ne
    tombent dans aucune des quatre boucles de TCRdist.
    """
    import json
    tous = set(); par_tcr = []
    for s in d[f"slots_{chaine}"]:
        sl = [tuple(x) for x in json.loads(s)]
        par_tcr.append(sl); tous.update(sl)
    ordre = sorted(tous); idx = {s: k for k, s in enumerate(ordre)}
    E = np.full((len(d), len(ordre)), -1, dtype=np.int16)
    for r, (sl, seq) in enumerate(zip(par_tcr, d[f"seq_{chaine}"])):
        for s, c in zip(sl, seq):
            E[r, idx[s]] = ix.get(c, -1)
    return E, ordre


def main():
    d = pd.read_csv(BASE / "corpus.csv")
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    msk = masque_hors_famille_stricte(va, vb)
    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    prof = pd.read_csv(BASE / "profil_contacts.csv")
    freq = {(r.chaine, int(r.imgt)): r.frequence for r in prof.itertuples()}

    Ea, sa = encode_tout(d, "a", ix); Eb, sb = encode_tout(d, "b", ix)
    print(f"positions IMGT disponibles : alpha {len(sa)}, beta {len(sb)}")

    def poids(ct, slots, f):
        return np.array([f(freq.get((ct, p), 0.0)) for p, _ in slots], dtype=np.float32)

    # reference TCRdist dans le meme cadre
    Ea_r, wa_r, _ = dm.encode(d, "seq_a", "slots_a", ix)
    Eb_r, wb_r, _ = dm.encode(d, "seq_b", "slots_b", ix)
    D_ref = matrice_paires(Ea_r, wa_r, D) + matrice_paires(Eb_r, wb_r, D)

    variantes = {
        "contacts (frequence)": lambda x: x,
        "contacts ^0,5": lambda x: x ** 0.5,
        "contacts ^2": lambda x: x ** 2,
        "contacts, seuil 0,10": lambda x: float(x >= 0.10),
    }
    i_ref, v_ref = precision_par_requete(D_ref, pm, don, masque_paires=msk)
    r0 = precision_at_k(D_ref, pm, don, masque_paires=msk)
    print(f"{'TCRdist (reference)':26s} P@1={r0['P@1']:.4f} P@10={r0['P@10']:.4f} "
          f"P@25={r0['P@25']:.4f} base={r0['taux_de_base']:.4f}")
    lignes = [dict(methode="TCRdist (reference)", **{k: r0[k] for k in
                   ("P@1", "P@10", "P@25", "taux_de_base", "n_requetes")},
                   delta_P10=0.0, ic_bas=0.0, ic_haut=0.0)]
    mats = {"TCRdist (reference)": D_ref}
    for nom, f in variantes.items():
        Dm = (matrice_paires(Ea, poids("A", sa, f), D)
              + matrice_paires(Eb, poids("B", sb, f), D))
        mats[nom] = Dm
        i_t, v_t = precision_par_requete(Dm, pm, don, masque_paires=msk)
        assert (i_t == i_ref).all()
        m, lo, hi = bootstrap_apparie(v_ref, v_t)
        r = precision_at_k(Dm, pm, don, masque_paires=msk)
        lignes.append(dict(methode=nom, **{k: r[k] for k in
                      ("P@1", "P@10", "P@25", "taux_de_base", "n_requetes")},
                      delta_P10=m, ic_bas=lo, ic_haut=hi))
        et = "  <-- IC exclut zero" if (lo > 0 or hi < 0) else ""
        print(f"{nom:26s} P@1={r['P@1']:.4f} P@10={r['P@10']:.4f} P@25={r['P@25']:.4f} "
              f"delta={m:+.4f} [{lo:+.4f};{hi:+.4f}]{et}", flush=True)
    np.save(BASE / "D_contacts.npy", mats["contacts (frequence)"])
    pd.DataFrame(lignes).to_csv(BASE / "tour7_poids_structuraux.csv", index=False)


if __name__ == "__main__":
    main()
