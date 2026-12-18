"""Tour 39 : confirmer C7 et k=100 sur IMMREP25, corpus jamais utilise par ce projet.

Protocole fige avant calcul dans analysis/PREENREGISTREMENT_tour39.md. Une seule passe, aucun
reglage. Les trois lectures declarees sont rapportees quelles qu'elles soient.

Le piege de ce corpus est la nomenclature Adaptive (TCRAV08-03). On ne la convertit pas de tete :
chaque gene candidat est retenu seulement si la germline ANARCI reproduit EXACTEMENT les CDR1 et
CDR2 que le fichier observe. Un nom qui ne passe pas ce test fait ecarter le recepteur.
"""
import json, os, re, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve(); sys.path.insert(0, str(ICI.parent))
from anarci import germlines                                                  # noqa: E402
from distances import lit_blosum, table_distance, encode, matrice_paires      # noqa: E402
from corpus_domaine import domaine                                            # noqa: E402
from evaluation import (masque_hors_famille_stricte, precision_par_requete,
                        echelle_locale)                                       # noqa: E402
from tour29_fond_externe import charge_fond, sigma_externe                    # noqa: E402
from tour38_plafond import compare, ligne                                     # noqa: E402

BASE = ICI.parents[1]
SOURCE = Path(os.environ.get("IMMREP25", Path.home() /
              "Desktop/Projects/tcr-structural/data_external/immrep25")) / "immrep2025_for_release.tsv"
_ALL = germlines.all_germlines


def _noms(seg, ch):
    return sorted({k.split("*")[0] for k in _ALL[seg][ch]["human"]})


def _germ(seg, ch, g):
    for k in sorted(_ALL[seg][ch]["human"]):
        if k.split("*")[0] == g:
            return _ALL[seg][ch]["human"][k]
    return None


def _boucle(g, a, b):
    return "".join(c for c in g[a - 1:b] if c != "-")


def candidats(nom, seg, ch):
    """Genes ANARCI compatibles avec un nom Adaptive, avant tout controle CDR."""
    tous = _noms(seg, ch)
    m = re.match(r"^TCR([AB])([VJ])(\d+)(?:-(\d+|X))?$", nom)
    alts = []
    if m is None and "/" in nom:                          # TCRBV03-01/03-02
        f = re.match(r"^TCR([AB])([VJ])(\d+)-", nom)
        if f is None:
            return []
        alts = [f"TR{f.group(1)}{f.group(2)}{int(f.group(3))}-{int(x.split('-')[-1])}"
                for x in nom.split("/")]
    elif m:
        ch2, sg, fam, g = m.groups()
        base = f"TR{ch2}{sg}{int(fam)}"
        alts = [base] if g in (None, "X") else [f"{base}-{int(g)}", base]
    out = [x for a in alts for x in tous if x == a or x.startswith(a + "/")]
    if not out:                                           # famille entiere (-X non resolu ci-dessus)
        f = re.match(r"^TCR([AB])([VJ])(\d+)", nom)
        if f is None:
            return []
        base = f"TR{f.group(1)}{f.group(2)}{int(f.group(3))}"
        out = [x for x in tous if x == base or x.startswith(base + "-") or x.startswith(base + "/")]
    return sorted(set(out))


def resout_v(nom, ch, cdr1, cdr2):
    """Un seul gene dont la germline porte EXACTEMENT ces CDR1 et CDR2, sinon None."""
    ok = [g for g in candidats(nom, "V", ch)
          if (gg := _germ("V", ch, g)) is not None
          and _boucle(gg, 27, 38) == cdr1 and _boucle(gg, 56, 65) == cdr2]
    return ok[0] if len(ok) == 1 else None


def resout_j(nom, ch):
    c = candidats(nom, "J", ch)
    return c[0] if len(c) == 1 else None


def construit():
    d = pd.read_csv(SOURCE, sep="\t")
    d = d[d.label == 1].drop_duplicates(subset=["tcra_cdr3", "tcrb_cdr3"]).reset_index(drop=True)
    print(f"IMMREP25 : {len(d)} recepteurs positifs uniques, {d.peptide.nunique()} peptides, "
          f"{d.hla.nunique()} HLA", flush=True)
    lignes, perdus = [], {"gene V": 0, "gene J": 0, "cadre IMGT": 0}
    for r in d.itertuples():
        va = resout_v(r.tcra_v, "A", r.tcra_cdr1, r.tcra_cdr2)
        vb = resout_v(r.tcrb_v, "B", r.tcrb_cdr1, r.tcrb_cdr2)
        if va is None or vb is None:
            perdus["gene V"] += 1; continue
        ja, jb = resout_j(r.tcra_j, "A"), resout_j(r.tcrb_j, "B")
        if ja is None or jb is None:
            perdus["gene J"] += 1; continue
        da, db = domaine(r.tcra_cdr3, va, ja, "A"), domaine(r.tcrb_cdr3, vb, jb, "B")
        if da is None or db is None:
            perdus["cadre IMGT"] += 1; continue
        lignes.append(dict(pmhc=r.peptide, donneur=r.hla, va=va, vb=vb,
                           cdr3_a=r.tcra_cdr3, cdr3_b=r.tcrb_cdr3,
                           seq_a=da[0], seq_b=db[0],
                           slots_a=json.dumps(da[1]), slots_b=json.dumps(db[1])))
    c = pd.DataFrame(lignes)
    tot = sum(perdus.values())
    print(f"  ecartes : {tot} ({100*tot/len(d):.1f} %) -> " +
          ", ".join(f"{k} {v}" for k, v in perdus.items()), flush=True)
    print(f"  corpus retenu : {len(c)} recepteurs, {c.pmhc.nunique()} peptides, "
          f"min par peptide {c.pmhc.value_counts().min()}", flush=True)
    return c


def main():
    c = construit()
    c.to_csv(BASE / "tables" / "tour39_corpus_immrep25.csv", index=False)
    M, L, F = lit_blosum(); T, ix = table_distance(M, L, F)
    Ea, wa, _ = encode(c, "seq_a", "slots_a", ix)
    Eb, wb, _ = encode(c, "seq_b", "slots_b", ix)
    D = matrice_paires(Ea, wa, T) + matrice_paires(Eb, wb, T)
    pm, don, n = c.pmhc.values, c.donneur.values, len(c)

    fond = charge_fond()
    f_ext = fond[~fond.cle.isin(set(c.cdr3_a + "|" + c.cdr3_b))]
    print(f"  fond externe : {len(f_ext)} utilises, {len(fond)-len(f_ext)} retires pour "
          f"recouvrement avec IMMREP25", flush=True)
    s_ext = np.maximum(sigma_externe(c, f_ext, T, ix), 1e-6)

    out = []
    for rn, msk in (("R1 hors famille V stricte", masque_hors_famille_stricte(c.va.values, c.vb.values)),
                    ("R3 toutes paires, meme HLA", np.ones((n, n), bool))):
        i0, v0 = precision_par_requete(D, pm, don, masque_paires=msk)
        print(f"\n  --- {rn} : {len(i0)} requetes notees ---", flush=True)
        for et, Dc in (("C1 echelle locale k=20", echelle_locale(D, 20)),
                       ("C6 echelle locale k=100", echelle_locale(D, 100)),
                       ("C7 echelle du fond externe", D / np.sqrt(s_ext)[None, :])):
            ic, vc = precision_par_requete(Dc, pm, don, masque_paires=msk)
            ligne("IMMREP25", rn, et, compare(i0, v0, ic, vc, pm, don, msk, 40), out)
    pd.DataFrame(out).to_csv(BASE / "tables" / "tour39_immrep25.csv", index=False)
    print("\n=== ecrit tour39_immrep25.csv ===")


if __name__ == "__main__":
    main()
