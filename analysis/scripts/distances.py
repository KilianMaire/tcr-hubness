"""Distance entre TCR dans le cadre IMGT, avec UN SEUL parametre libre : l'alphabet.

L'idee du banc. TCRdist compare les boucles residu a residu, avec BLOSUM62 et le CDR3 pese
trois fois. On garde EXACTEMENT ce squelette (memes positions, memes poids, meme penalite de
trou) et on remplace le seul alphabet : acides amines contre etats structuraux 3Di predits.
Toute difference de performance vient donc de l'alphabet, et de rien d'autre.

Mise a l'echelle des deux matrices. Les scores de BLOSUM62 et de mat3di ne vivent pas sur la
meme echelle. On passe par le DEFICIT de similarite, qui vaut zero a l'identique :

    deficit(a,b) = (S(a,a) + S(b,b)) / 2  -  S(a,b)

puis on divise par le deficit MEDIAN de la matrice, pondere par les frequences de fond, et on
plafonne a 1. Les deux alphabets ont ainsi la meme distance mediane de substitution, et le trou
vaut le plafond, soit 1.
"""
from __future__ import annotations
import os, json
from pathlib import Path

import numpy as np
import pandas as pd

ICI = Path(__file__).resolve()
BASE = ICI.parents[1]
MAT3DI = Path(os.environ.get("MAT3DI", ICI.parents[2] / "data" / "mat3di.out"))

# Boucles IMGT retenues par TCRdist, et leur poids. Le cadre est ignore, comme chez TCRdist.
REGIONS = {"CDR1": (range(27, 39), 1.0), "CDR2": (range(56, 66), 1.0),
           "CDR2.5": (range(81, 87), 1.0), "CDR3": (range(105, 118), 3.0)}


def lit_matrice_3di():
    lignes = [l for l in MAT3DI.read_text().splitlines() if not l.startswith("#") and l.strip()]
    lettres = lignes[0].split()
    M = {}
    for l in lignes[1:]:
        f = l.split()
        for c, v in zip(lettres, f[1:]):
            M[(f[0].lower(), c.lower())] = float(v)
    fond = {c.lower(): f for c, f in zip(lettres, [
        0.0489372, 0.0306991, 0.101049, 0.0329671, 0.0276149, 0.0416262, 0.0452521,
        0.030876, 0.0297251, 0.0607036, 0.0150238, 0.0215826, 0.0783843, 0.0512926,
        0.0264886, 0.0610702, 0.0201311, 0.215998, 0.0310265, 0.0295417, 0.00001])}
    return M, [c.lower() for c in lettres], fond


def lit_blosum():
    from Bio.Align import substitution_matrices
    B = substitution_matrices.load("BLOSUM62")
    lettres = [c for c in B.alphabet if c.isalpha() and c not in "BZXJUO*"]
    M = {(a, b): float(B[a, b]) for a in lettres for b in lettres}
    # frequences de fond de BLOSUM62 (Henikoff), suffisantes pour fixer une mediane
    f = dict(zip("ARNDCQEGHILKMFPSTWYV", [
        .074, .052, .045, .054, .025, .034, .054, .074, .026, .068,
        .099, .058, .025, .047, .039, .057, .051, .013, .032, .073]))
    return M, lettres, {c: f.get(c, .05) for c in lettres}


def table_distance(M, lettres, fond):
    """Rend un tableau carre de distances dans [0,1], nul a l'identique."""
    n = len(lettres)
    D = np.zeros((n, n), dtype=np.float32)
    for i, a in enumerate(lettres):
        for j, b in enumerate(lettres):
            D[i, j] = (M[(a, a)] + M[(b, b)]) / 2.0 - M[(a, b)]
    D = np.maximum(D, 0.0)
    w = np.array([fond[c] for c in lettres], dtype=np.float64)
    w = np.outer(w, w)
    hors = ~np.eye(n, dtype=bool)
    # mediane ponderee du deficit sur les paires non identiques
    v, p = D[hors].ravel(), w[hors].ravel()
    o = np.argsort(v)
    med = v[o][np.searchsorted(np.cumsum(p[o]) / p.sum(), 0.5)]
    return np.minimum(D / med, 1.0).astype(np.float32), {c: i for i, c in enumerate(lettres)}


def encode(corpus, colonne_seq, colonne_slots, index_lettre):
    """Matrice (n_tcr, n_slots) d'indices de lettres, -1 pour un emplacement absent.

    Les emplacements sont l'UNION de ceux vus dans le corpus, restreints aux boucles, et
    ordonnes par (position IMGT, numero d'insertion).
    """
    tous = set()
    slots_par_tcr = []
    for s in corpus[colonne_slots]:
        sl = [tuple(x) for x in json.loads(s)]
        slots_par_tcr.append(sl)
        tous.update(sl)
    garde = {}
    for (p, i) in tous:
        for nom, (rg, poids) in REGIONS.items():
            if p in rg:
                garde[(p, i)] = poids
    ordre = sorted(garde)
    idx = {s: k for k, s in enumerate(ordre)}
    n = len(corpus)
    E = np.full((n, len(ordre)), -1, dtype=np.int16)
    for r, (sl, seq) in enumerate(zip(slots_par_tcr, corpus[colonne_seq])):
        for s, c in zip(sl, seq):
            k = idx.get(s)
            if k is not None:
                E[r, k] = index_lettre.get(c, -1)
    poids = np.array([garde[s] for s in ordre], dtype=np.float32)
    return E, poids, ordre


def matrice_paires(E, poids, D):
    """Distance sommee sur les emplacements. Un emplacement absent d'un cote coute le plafond."""
    n, m = E.shape
    out = np.zeros((n, n), dtype=np.float32)
    Dx = np.ones((D.shape[0] + 1, D.shape[1] + 1), dtype=np.float32)   # ligne/colonne du trou
    Dx[:-1, :-1] = D
    Dx[-1, -1] = 0.0                                                    # deux trous : rien a payer
    Ex = np.where(E < 0, D.shape[0], E).astype(np.int32)
    for k in range(m):
        col = Ex[:, k]
        out += poids[k] * Dx[col[:, None], col[None, :]]
    return out
