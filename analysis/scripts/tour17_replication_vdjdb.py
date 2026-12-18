"""Tour 17 : replication independante sur VDJdb.

Le resultat des tours 10 a 13 vient d'UN corpus, quatre donneurs, dix blocs. Avant d'y croire il
faut le rejouer ailleurs. VDJdb est independant du corpus dextramere au niveau du recepteur
(le stage 41 avait mesure 1,1 pour cent de recouvrement) et son etiquette a une provenance
DIFFERENTE : appariement de sequence publie, non liaison d'un dextramere.

Deux reserves, ecrites d'avance :
  - l'etiquette VDJdb vient de la sequence, ce qui avantage plutot une methode de sequence
    comme TCRdist. La replication est donc CONSERVATRICE pour nous, pas complaisante.
  - il n'y a pas de donneur exploitable ; on bloque sur l'ALLELE HLA restreignant, ce qui donne
    des negatives « meme molecule presentatrice, epitope different ».

Instantane vdjdb-2026-06-03, empreinte du depot enregistree dans data/DATA_LOCATIONS.md.
"""
import os, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
sys.path.insert(0, str(ICI.parents[3] / "analysis/stage41_corpus_dextramere/scripts"))
from corpus_domaine import domaine                                          # noqa: E402
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                     # noqa: E402
from tour7_poids_structuraux import encode_tout                             # noqa: E402
BASE = ICI.parents[1]
VDJDB = Path(os.environ.get("VDJDB", ICI.parents[2] / "data" / "vdjdb_full.txt"))
PLAFOND_PAR_EPITOPE = 350       # borne la taille de la matrice, fixee avant de regarder
MIN_PAR_BLOC = 40
NBOOT = 4000


def charge():
    d = pd.read_csv(VDJDB, sep="\t", low_memory=False)
    d = d[d.species == "HomoSapiens"]
    d = d.dropna(subset=["cdr3.alpha", "cdr3.beta", "v.alpha", "j.alpha",
                         "v.beta", "j.beta", "antigen.epitope", "mhc.a"])
    for c in ("v.alpha", "j.alpha", "v.beta", "j.beta"):
        d[c] = d[c].str.split("*").str[0]
    d["clone"] = (d["v.alpha"] + "|" + d["cdr3.alpha"] + "|"
                  + d["v.beta"] + "|" + d["cdr3.beta"])
    n0 = d.clone.nunique()
    amb = d.groupby("clone")["antigen.epitope"].nunique()
    d = d[~d.clone.isin(set(amb[amb > 1].index))]
    d = d.drop_duplicates("clone")
    print(f"VDJdb : {n0} clonotypes apparies -> {len(d)} apres retrait des ambigus")
    v = d["antigen.epitope"].value_counts()
    d = d[d["antigen.epitope"].isin(v[v >= 60].index)]
    d = (d.groupby("antigen.epitope", group_keys=False)
           .apply(lambda g: g.sample(min(len(g), PLAFOND_PAR_EPITOPE), random_state=20260825)))
    print(f"apres seuil 60 et plafond {PLAFOND_PAR_EPITOPE} : {len(d)} clonotypes, "
          f"{d['antigen.epitope'].nunique()} epitopes, {d['mhc.a'].nunique()} alleles")
    d = d.rename(columns={"cdr3.alpha": "ca", "v.alpha": "va", "j.alpha": "ja",
                          "cdr3.beta": "cb", "v.beta": "vb", "j.beta": "jb",
                          "antigen.epitope": "ep", "mhc.a": "hla"})
    lignes, rejets = [], 0
    import json
    for r in d.itertuples():
        da = domaine(r.ca, r.va, r.ja, "A")
        db = domaine(r.cb, r.vb, r.jb, "B")
        if da is None or db is None:
            rejets += 1
            continue
        lignes.append(dict(uid=f"v{len(lignes):05d}", pmhc=r.ep, donneur=r.hla,
                           va=r.va, vb=r.vb, cdr3_a=r.ca, cdr3_b=r.cb,
                           seq_a=da[0], seq_b=db[0],
                           slots_a=json.dumps(da[1]), slots_b=json.dumps(db[1])))
    print(f"domaine non reconstruit : {rejets}")
    return pd.DataFrame(lignes)


def main():
    f = BASE / "corpus_vdjdb.csv"
    d = pd.read_csv(f) if f.exists() else charge()
    if not f.exists():
        d.to_csv(f, index=False)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    print(f"{len(d)} clonotypes, {d.pmhc.nunique()} epitopes, {d.donneur.nunique()} alleles")
    msk = masque_hors_famille_stricte(va, vb)

    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    D_ref = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
    prof = pd.read_csv(BASE / "profil_contacts.csv")
    freq = {(r.chaine, int(r.imgt)): r.frequence for r in prof.itertuples()}
    Ta, sa = encode_tout(d, "a", ix); Tb, sb = encode_tout(d, "b", ix)
    pa = np.array([freq.get(("A", p), 0.0) for p, _ in sa], dtype=np.float32)
    pb = np.array([freq.get(("B", p), 0.0) for p, _ in sb], dtype=np.float32)
    D_con = matrice_paires(Ta, pa, D) + matrice_paires(Tb, pb, D)
    jeux = {"TCRdist": D_ref, "contacts": D_con,
            "echelle locale": echelle_locale(D_ref),
            "contacts + echelle locale": echelle_locale(D_con)}

    idx0, v0 = precision_par_requete(D_ref, pm, don, masque_paires=msk)
    base = np.empty(len(idx0))
    for r, i in enumerate(idx0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pm[idx0], don[idx0])])
    blocs = {b: np.where(cle == b)[0] for b in np.unique(cle)
             if (cle == b).sum() >= MIN_PAR_BLOC}
    print(f"blocs (epitope x allele) d'au moins {MIN_PAR_BLOC} requetes : {len(blocs)}")
    rng = np.random.default_rng(20260825)
    tir = {b: rng.integers(0, len(i), (NBOOT, len(i))) for b, i in blocs.items()}
    gm = lambda v: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                  for i in blocs.values()]))

    def boot(v):
        o = np.empty(NBOOT)
        for t in range(NBOOT):
            o[t] = np.mean([v[i[tir[b][t]]].mean() / max(base[i[tir[b][t]]].mean(), 1e-9)
                            for b, i in blocs.items()])
        return o

    b0 = boot(v0); g0 = gm(v0)
    print(f"\n=== VDJdb, gain macro P@10, hors famille stricte, meme allele ===")
    print(f"{'TCRdist':28s} {g0:.4f}")
    out = [dict(methode="TCRdist", gain=g0, delta=0.0, ic_bas=0.0, ic_haut=0.0)]
    for nom, Dm in jeux.items():
        if nom == "TCRdist":
            continue
        _, v = precision_par_requete(Dm, pm, don, masque_paires=msk)
        diff = boot(v) - b0
        lo, hi = np.percentile(diff, [2.5, 97.5])
        print(f"{nom:28s} {gm(v):.4f} delta {gm(v)-g0:+.4f} [{lo:+.4f};{hi:+.4f}]"
              + ("  <-- IC exclut zero" if lo > 0 else ""), flush=True)
        out.append(dict(methode=nom, gain=gm(v), delta=gm(v) - g0, ic_bas=lo, ic_haut=hi))
    pd.DataFrame(out).to_csv(BASE / "tour17_vdjdb.csv", index=False)


if __name__ == "__main__":
    main()
