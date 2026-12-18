"""Tour 22 : troisième corpus, McPAS-TCR, et mesure du RECOUVREMENT avec VDJdb.

Pourquoi ce corpus. ITRAP et VDJdb ont déjà répliqué l'effet, mais une base peut hériter des
mêmes études qu'une autre. McPAS-TCR est curée séparément. On mesure donc d'abord combien de ses
clonotypes sont DÉJÀ dans notre échantillon VDJdb : sans ce chiffre, « troisième corpus » ne veut
rien dire.

Note sur IMMREP22 : ce banc est construit À PARTIR de VDJdb (téléchargement du 23 juin 2022). Il
ne peut donc pas servir de réplication indépendante de notre réplication VDJdb, et il est employé
ailleurs comme point de comparaison publié, pas comme corpus.

Source : McPAS-TCR, non versionné ici (voir data/PROVENANCE.md). Le chemin se donne par la
variable d'environnement MCPAS_CSV ; à défaut, data/mcpas.csv à la racine du dépôt.
"""
import os, sys, re, json, warnings
from pathlib import Path
import numpy as np, pandas as pd

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from corpus_domaine import domaine                                          # noqa: E402
from distances import lit_blosum, table_distance, encode, matrice_paires    # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                     # noqa: E402
BASE = ICI.parents[1]
MCPAS = Path(os.environ.get("MCPAS_CSV", ICI.parents[2] / "data" / "mcpas.csv"))
MIN_BLOC = 30
NBOOT = 4000


from anarci import germlines as _germ
_REF = {(s, c): {k.split("*")[0] for k in _germ.all_germlines[s][c]["human"]}
        for s in ("V", "J") for c in ("A", "B")}


def gene(x, prefixe, seg, chaine):
    """Resout un nom de gene McPAS contre la reference ANARCI.

    McPAS melange trois conventions dans la meme colonne, et les confondre coutait 670
    clonotypes sur 891 :
      - l'allele ecrit avec un tiret : TRAV2-01 vaut TRAV2, pas un sous-gene ;
      - le sous-gene a zero non significatif : TRBV6-05 vaut TRBV6-5 ;
      - le suffixe de locus duplique omis : TRAV29 s'ecrit TRAV29/DV5 chez IMGT.
    On essaie les lectures dans cet ordre et on ne garde que ce que la reference connait : un
    sous-gene absent de la reference ne peut etre qu'un allele.
    """
    if not isinstance(x, str):
        return None
    g = x.split(":")[0].split("*")[0].strip()
    if not g.startswith(prefixe):
        return None
    ref = _REF[(seg, chaine)]
    if g in ref:
        return g
    import re as _re
    m = _re.match(r"^(.*?)-0*(\d+)$", g)
    if m:
        for essai in (f"{m.group(1)}-{m.group(2)}", m.group(1)):
            if essai in ref:
                return essai
    for r in ref:
        if r.startswith(g + "/"):
            return r
    if g + "-1" in ref:
        return g + "-1"
    return None


def hla(x):
    """Normalise l'ecriture de l'allele CMH.

    McPAS ecrit le MEME allele de deux facons, 'HLA-A2:01' et 'HLA-A*02:01'. Les laisser tels
    quels scinde un bloc en deux et casse la restriction « meme molecule presentatrice ».
    """
    import re as _re
    if not isinstance(x, str):
        return None
    g = x.strip().replace("*", "").replace("HLA-", "")
    m = _re.match(r"^([A-Z]+)0*(\d+)(?::0*(\d+))?", g)
    if not m:
        return "HLA-" + g
    return f"HLA-{m.group(1)}*{int(m.group(2)):02d}" + (
        f":{int(m.group(3)):02d}" if m.group(3) else "")


def charge():
    d = pd.read_csv(MCPAS, low_memory=False)
    d = d[d.Species == "Human"].dropna(
        subset=["CDR3.alpha.aa", "CDR3.beta.aa", "TRAV", "TRAJ", "TRBV", "TRBJ",
                "Epitope.peptide", "MHC"])
    d = d.rename(columns={"CDR3.alpha.aa": "ca", "CDR3.beta.aa": "cb",
                          "Epitope.peptide": "ep", "MHC": "hla"})
    for c, pre, seg, ch in (("TRAV", "TRAV", "V", "A"), ("TRAJ", "TRAJ", "J", "A"),
                            ("TRBV", "TRBV", "V", "B"), ("TRBJ", "TRBJ", "J", "B")):
        d[c] = d[c].map(lambda x, pre=pre, seg=seg, ch=ch: gene(x, pre, seg, ch))
    d = d.dropna(subset=["TRAV", "TRAJ", "TRBV", "TRBJ"])
    d["hla"] = d.hla.map(hla)
    d = d.dropna(subset=["hla"])
    d["clone"] = d.TRAV + "|" + d.ca + "|" + d.TRBV + "|" + d.cb
    amb = d.groupby("clone").ep.nunique()
    n_amb = int((amb > 1).sum())
    d = d[~d.clone.isin(set(amb[amb > 1].index))].drop_duplicates("clone")
    print(f"McPAS humain apparie : {len(d) + n_amb} clonotypes, {n_amb} ecartes pour ambiguite")

    # RECOUVREMENT avec notre echantillon VDJdb, au niveau du recepteur
    v = pd.read_csv(BASE / "corpus_vdjdb.csv")
    cle_v = set(v.va + "|" + v.cdr3_a + "|" + v.vb + "|" + v.cdr3_b)
    comm = d.clone.isin(cle_v)
    print(f"recouvrement avec l'echantillon VDJdb : {int(comm.sum())} clonotypes "
          f"({100*comm.mean():.1f} % de McPAS)")
    d = d[~comm]
    print(f"apres retrait du recouvrement : {len(d)} clonotypes")

    lignes, rejets = [], 0
    for r in d.itertuples():
        da = domaine(r.ca, r.TRAV, r.TRAJ, "A")
        db = domaine(r.cb, r.TRBV, r.TRBJ, "B")
        if da is None or db is None:
            rejets += 1
            continue
        lignes.append(dict(uid=f"m{len(lignes):05d}", pmhc=r.ep, donneur=r.hla,
                           va=r.TRAV, vb=r.TRBV, cdr3_a=r.ca, cdr3_b=r.cb,
                           seq_a=da[0], seq_b=db[0],
                           slots_a=json.dumps(da[1]), slots_b=json.dumps(db[1])))
    print(f"domaine non reconstruit (gene absent d'ANARCI) : {rejets}")
    return pd.DataFrame(lignes)


def main():
    f = BASE / "corpus_mcpas.csv"
    d = charge()
    d.to_csv(f, index=False)
    pm, don, va, vb = d.pmhc.values, d.donneur.values, d.va.values, d.vb.values
    print(f"{len(d)} clonotypes, {d.pmhc.nunique()} epitopes, {d.donneur.nunique()} allotypes CMH")
    msk = masque_hors_famille_stricte(va, vb)

    M, L, F = lit_blosum(); D, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(d, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(d, "seq_b", "slots_b", ix)
    Dref = matrice_paires(Ea, wa, D) + matrice_paires(Eb, wb, D)
    Dloc = echelle_locale(Dref)

    idx0, v0 = precision_par_requete(Dref, pm, don, masque_paires=msk)
    base = np.empty(len(idx0))
    for r, i in enumerate(idx0):
        c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
        base[r] = (pm[c] == pm[i]).mean()
    cle = np.array([f"{a}|{c}" for a, c in zip(pm[idx0], don[idx0])])
    blocs = {x: np.where(cle == x)[0] for x in np.unique(cle) if (cle == x).sum() >= MIN_BLOC}
    # Un bloc dont le taux de base frole 1 ne peut RIEN montrer : il n'y a pas de place au-dessus.
    degen = {b for b, i in blocs.items() if base[i].mean() > 0.90}
    for b in degen:
        print(f"    bloc ecarte, taux de base {base[blocs[b]].mean():.4f} > 0,90 : {b}")
        del blocs[b]
    print(f"blocs (epitope x CMH) d'au moins {MIN_BLOC} requetes : {len(blocs)}")
    for b, i in blocs.items():
        print(f"    {b:28s} n={len(i):4d} taux de base {base[i].mean():.4f}")
    if not blocs:
        print("aucun bloc exploitable"); return
    idx1, v1 = precision_par_requete(Dloc, pm, don, masque_paires=msk)
    assert (idx1 == idx0).all()
    gm = lambda v: float(np.mean([v[i].mean() / max(base[i].mean(), 1e-9)
                                  for i in blocs.values()]))
    rng = np.random.default_rng(20260825)
    tir = {b: rng.integers(0, len(i), (NBOOT, len(i))) for b, i in blocs.items()}
    bo = lambda v: np.array([np.mean([v[i[tir[b][t]]].mean()
                                      / max(base[i[tir[b][t]]].mean(), 1e-9)
                                      for b, i in blocs.items()]) for t in range(NBOOT)])
    dd = bo(v1) - bo(v0); lo, hi = np.percentile(dd, [2.5, 97.5])
    print(f"\n=== McPAS-TCR, gain macro P@10, hors famille stricte, meme CMH ===")
    print(f"  TCRdist        {gm(v0):.4f}")
    print(f"  echelle locale {gm(v1):.4f}   delta {gm(v1)-gm(v0):+.4f} [{lo:+.4f};{hi:+.4f}]"
          + ("  <-- IC exclut zero" if lo > 0 else ""))
    from scipy.stats import skew
    for nom, X in (("TCRdist", Dref), ("echelle locale", Dloc)):
        Dm = X.copy(); np.fill_diagonal(Dm, np.inf)
        N = np.bincount(np.argsort(Dm, axis=1)[:, :10].ravel(), minlength=len(X))
        print(f"  {nom:16s} asymetrie N_10 {skew(N):+.4f}  jamais tires {int((N==0).sum())}"
              f" sur {len(N)}")
    # nul a etiquettes permutees dans l'allotype, meme protocole que le tour 21
    rngn = np.random.default_rng(20260825)
    dn = []
    for t in range(20):
        pp = pm.copy()
        for g in np.unique(don):
            i = np.where(don == g)[0]
            pp[i] = rngn.permutation(pm[i])
        a = precision_par_requete(Dref, pp, don, masque_paires=msk)
        b = precision_par_requete(Dloc, pp, don, masque_paires=msk)
        bb = np.empty(len(a[0]))
        for r, i in enumerate(a[0]):
            c = np.where(msk[i] & (don == don[i]))[0]; c = c[c != i]
            bb[r] = (pp[c] == pp[i]).mean()
        cl = np.array([f"{x}|{y}" for x, y in zip(pp[a[0]], don[a[0]])])
        bl = [np.where(cl == x)[0] for x in np.unique(cl) if (cl == x).sum() >= MIN_BLOC]
        if not bl:
            continue
        g0 = np.mean([a[1][i].mean() / max(bb[i].mean(), 1e-9) for i in bl])
        g1 = np.mean([b[1][i].mean() / max(bb[i].mean(), 1e-9) for i in bl])
        dn.append(g1 - g0)
    dn = np.array(dn)
    print(f"  nul a etiquettes permutees ({len(dn)} tirages) : delta {dn.mean():+.4f} "
          f"+/- {dn.std():.4f} ; observe a z = "
          f"{(gm(v1)-gm(v0)-dn.mean())/max(dn.std(),1e-9):+.1f}")
    pd.DataFrame([dict(corpus="McPAS", gain_tcrdist=gm(v0), gain_echelle=gm(v1),
                       delta=gm(v1)-gm(v0), ic_bas=lo, ic_haut=hi, blocs=len(blocs),
                       n=len(d))]).to_csv(BASE / "tour22_mcpas.csv", index=False)


if __name__ == "__main__":
    main()
