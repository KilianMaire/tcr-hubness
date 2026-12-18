"""Tour 6 : demander aux structures RESOLUES quelles positions IMGT touchent le peptide.

Les tours 2 et 3 ont montre que reoptimiser les poids SUR LE BANC ne transfere pas : quatre
donneurs ne suffisent pas et l'apprentissage se rabat sur la longueur du CDR3. On va donc
chercher les poids AILLEURS, dans une source qui n'a rien a voir avec le banc : les 546
complexes TCR-pMHC resolus de TCR3d.

Pour chaque complexe on numerote les deux chaines du TCR en IMGT avec ANARCI, on repere le
peptide, et on compte a quelle FREQUENCE chaque position IMGT touche le peptide (atome lourd a
moins de 4,5 angstroms). Cette frequence devient le poids de la position dans la distance.

C'est de la structure, mais employee comme un a priori sur CE QUI COMPTE, et non comme une
representation par recepteur. Rien n'est ajuste sur le corpus dextramere.

Sortie : profil_contacts.csv
"""
from __future__ import annotations
import os, sys, warnings
from collections import defaultdict
from pathlib import Path

import numpy as np, pandas as pd

warnings.filterwarnings("ignore")
ICI = Path(__file__).resolve()
BASE = ICI.parents[1]
PDBS = Path(os.environ.get("TCR3D", ICI.parents[2] / "data" / "TCR_complexes"))
SEUIL = 4.5
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
       "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
       "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def lit_pdb(p):
    """Rend {chaine: (liste de (resseq, aa), tableau d'atomes (n,3), indice de residu par atome)}."""
    ch = defaultdict(lambda: ([], [], []))
    vus = defaultdict(dict)
    for l in p.read_text().splitlines():
        if not l.startswith("ATOM"):
            continue
        if l[76:78].strip() == "H" or l[16] not in (" ", "A"):
            continue
        aa = AA3.get(l[17:20].strip())
        if aa is None:
            continue
        c, cle = l[21], (l[22:27])
        res, xyz, idx = ch[c]
        if cle not in vus[c]:
            vus[c][cle] = len(res)
            res.append((cle, aa))
        xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
        idx.append(vus[c][cle])
    return {c: (r, np.array(x, dtype=np.float32), np.array(i)) for c, (r, x, i) in ch.items()}


def numerote(seq):
    """Numerotation IMGT par ANARCI. Rend (type de chaine, liste de positions par residu)."""
    from anarci import run_anarci
    out = run_anarci([("s", seq)], scheme="imgt", ncpu=1)
    num, det = out[1][0], out[2][0]
    if not num or not det:
        return None, None
    ct = det[0]["chain_type"]
    if ct not in ("A", "B"):
        return None, None
    debut = num[0][1]
    pos = [None] * len(seq)
    k = debut
    for (p, ins), aa in num[0][0]:
        if aa == "-":
            continue
        pos[k] = p
        k += 1
    return ct, pos


def main():
    fichiers = sorted(PDBS.glob("*.pdb"))
    compte = {"A": defaultdict(int), "B": defaultdict(int)}
    vus = {"A": 0, "B": 0}
    echecs = {"pas de peptide": 0, "pas de chaine TCR numerotee": 0}
    for n, p in enumerate(fichiers):
        ch = lit_pdb(p)
        pep = [c for c, (r, _, _) in ch.items() if 7 <= len(r) <= 16]
        if not pep:
            echecs["pas de peptide"] += 1
            continue
        cp = max(pep, key=lambda c: len(ch[c][0]))
        xyz_p = ch[cp][1]
        trouve = 0
        for c, (res, xyz, idx) in ch.items():
            if c == cp or not (90 <= len(res) <= 140):
                continue
            ct, pos = numerote("".join(a for _, a in res))
            if ct is None:
                continue
            trouve += 1
            vus[ct] += 1
            d2 = ((xyz[:, None, :] - xyz_p[None, :, :]) ** 2).sum(-1)
            proche = (d2 < SEUIL ** 2).any(axis=1)
            touche = set(idx[proche])
            for r in touche:
                if pos[r] is not None:
                    compte[ct][pos[r]] += 1
        if not trouve:
            echecs["pas de chaine TCR numerotee"] += 1
        if (n + 1) % 100 == 0:
            print(f"  {n+1}/{len(fichiers)} complexes", flush=True)

    lignes = []
    for ct in ("A", "B"):
        for pos, k in sorted(compte[ct].items()):
            lignes.append(dict(chaine=ct, imgt=pos, complexes=vus[ct], contacts=k,
                               frequence=k / vus[ct]))
    d = pd.DataFrame(lignes)
    d.to_csv(BASE / "profil_contacts.csv", index=False)
    print(f"complexes lus {len(fichiers)}, chaines alpha {vus['A']}, beta {vus['B']}")
    print(f"echecs : {echecs}")
    for ct in ("A", "B"):
        t = d[d.chaine == ct].nlargest(12, "frequence")
        print(f"\nchaine {ct}, douze positions IMGT les plus souvent au contact du peptide :")
        print("  " + "  ".join(f"{int(r.imgt)}:{r.frequence:.2f}" for r in t.itertuples()))


if __name__ == "__main__":
    main()
