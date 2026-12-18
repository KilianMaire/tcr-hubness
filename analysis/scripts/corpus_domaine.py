"""Construit, pour chaque clonotype du corpus dextramere, le DOMAINE VARIABLE complet des deux
chaines, place dans le cadre IMGT a 128 positions.

Pourquoi ce cadre. Les germlines livrees par ANARCI sont deja des chaines de 128 caracteres
indexees par la position IMGT (indice i = position i+1). Le gene V remplit 1 a 104, le gene J
remplit 118 a 128, et le CDR3 observe remplit la boucle 105 a 117 selon la regle de trous
d'IMGT. Toutes les chaines d'un meme locus sont donc alignees position par position SANS
alignement de sequence, ce qui est exactement ce qu'il faut pour comparer deux representations
(acides amines contre etats 3Di) sur les memes positions.

Sortie : corpus.csv (un clonotype par ligne, avec les deux sequences et les deux cadres) et
domaines.fasta (deux entrees par clonotype, pour ProstT5).
"""
from __future__ import annotations
import json
import sys
from pathlib import Path

from anarci import germlines

ICI = Path(__file__).resolve()
RACINE = ICI.parents[3]
SORTIE = ICI.parents[1]
sys.path.insert(0, str(RACINE / "analysis/stage41_corpus_dextramere/scripts"))

_ALL = germlines.all_germlines
BOUCLE = list(range(105, 118))                      # 13 emplacements IMGT du CDR3
# Ordre de creation des trous quand le CDR3 est plus court que 13, convention IMGT : on creuse
# au sommet de la boucle, d'abord 111 puis 112, puis on s'ecarte symetriquement.
ORDRE_TROUS = [111, 112, 110, 113, 109, 114, 108, 115, 107, 116, 106, 117, 105]


def _germline(seg, chaine, gene):
    """Premier allele du gene, chaine de 128 caracteres indexee par la position IMGT."""
    for k in sorted(_ALL[seg][chaine]["human"]):
        if k.split("*")[0] == gene:
            return _ALL[seg][chaine]["human"][k]
    return None


def emplacements_cdr3(n):
    """Emplacements IMGT portant les n residus de la BOUCLE du CDR3 (hors 104 et 118).

    n <= 13 : on retire des emplacements dans l'ordre IMGT.
    n  > 13 : on insere en 111.1, 111.2, ... et 112.1, 112.2, ..., les insertions de 112 se
    lisant a rebours, ce qui est la convention IMGT.
    """
    if n <= 13:
        retires = set(ORDRE_TROUS[: 13 - n])
        return [(p, 0) for p in BOUCLE if p not in retires]
    m = n - 13
    ins111 = (m + 1) // 2
    ins112 = m // 2
    out = [(p, 0) for p in range(105, 112)]
    out += [(111, i) for i in range(1, ins111 + 1)]
    out += [(112, i) for i in range(ins112, 0, -1)]
    out += [(p, 0) for p in range(112, 118)]
    return out


def domaine(cdr3, v, j, chaine):
    """Rend (sequence AA, liste d'emplacements IMGT) ou None si un gene manque.

    Le CDR3 arrive dans la convention 10x : il commence par la cysteine 104 et finit par la
    phenylalanine (ou le tryptophane) 118, toutes deux hors boucle.
    """
    gv, gj = _germline("V", chaine, v), _germline("J", chaine, j)
    if gv is None or gj is None or len(cdr3) < 5:
        return None
    slots, aas = [], []
    for p in range(1, 105):                          # cadre V, jusqu'a la cysteine 104 incluse
        c = gv[p - 1]
        if c != "-":
            slots.append((p, 0)); aas.append(c)
    boucle = cdr3[1:-1]
    for (p, i), c in zip(emplacements_cdr3(len(boucle)), boucle):
        slots.append((p, i)); aas.append(c)
    for p in range(118, 129):                        # cadre J, a partir de la 118
        c = gj[p - 1]
        if c != "-":
            slots.append((p, 0)); aas.append(c)
    # La cysteine 104 vient du V et la 118 du J : on impose les residus REELLEMENT observes,
    # le rognage exonucleasique pouvant les avoir changes.
    aas[slots.index((104, 0))] = cdr3[0]
    aas[slots.index((118, 0))] = cdr3[-1]
    return "".join(aas), slots


def main():
    from corpus import charge
    g, _ = charge()
    lignes, fasta, rejets = [], [], 0
    for r in g.itertuples():
        da = domaine(r.cdr3_a, r.va, r.ja, "A")
        db = domaine(r.cdr3_b, r.vb, r.jb, "B")
        if da is None or db is None:
            rejets += 1
            continue
        uid = f"c{len(lignes):05d}"
        lignes.append(dict(uid=uid, pmhc=r.peptide_HLA, donneur=r.sample_id,
                           va=r.va, ja=r.ja, vb=r.vb, jb=r.jb,
                           cdr3_a=r.cdr3_a, cdr3_b=r.cdr3_b,
                           seq_a=da[0], seq_b=db[0],
                           slots_a=json.dumps(da[1]), slots_b=json.dumps(db[1])))
        fasta.append(f">{uid}__A\n{da[0]}")
        fasta.append(f">{uid}__B\n{db[0]}")

    import pandas as pd
    d = pd.DataFrame(lignes)
    d.to_csv(SORTIE / "corpus.csv", index=False)
    (SORTIE / "domaines.fasta").write_text("\n".join(fasta) + "\n")
    print(f"domaine non reconstruit : {rejets}")
    print(f"ecrit {len(d)} clonotypes, {d.pmhc.nunique()} pMHC, {d.donneur.nunique()} donneurs")
    print(f"longueurs alpha {d.seq_a.str.len().min()}-{d.seq_a.str.len().max()}, "
          f"beta {d.seq_b.str.len().min()}-{d.seq_b.str.len().max()}")


if __name__ == "__main__":
    main()
