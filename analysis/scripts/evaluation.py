"""Banc d'evaluation : retrouver le pMHC d'un TCR par ses plus proches voisins.

Deux regimes, et le second est le seul qui juge autre chose que la germline :
  OUVERT   toutes les paires du meme donneur ; le gene V peut aider.
  CONTROLE seules les paires qui partagent le gene V alpha ET le gene V beta ; la germline est
           constante sur chaque paire notee, donc tout ce qui reste vient de la jonction.

On reste TOUJOURS a l'interieur d'un donneur : dans ce corpus le peptide et le donneur sont
largement confondus, si bien qu'une comparaison entre donneurs noterait le donneur.
"""
from __future__ import annotations
import numpy as np


def precision_at_k(D, pmhc, groupe, ks=(1, 5, 10, 25), masque_paires=None):
    """Precision moyenne au sommet k, requete par requete.

    groupe : etiquette qui borne les comparaisons (le donneur).
    masque_paires : booleen (n,n) ; une paire False n'est jamais candidate.
    """
    n = len(pmhc)
    res = {k: [] for k in ks}
    res["n_requetes"] = 0
    base = []
    for g in np.unique(groupe):
        idx = np.where(groupe == g)[0]
        if len(idx) < 3:
            continue
        sub = D[np.ix_(idx, idx)].copy()
        y = pmhc[idx]
        ok = np.ones_like(sub, dtype=bool)
        if masque_paires is not None:
            ok = masque_paires[np.ix_(idx, idx)]
        np.fill_diagonal(ok, False)
        sub = np.where(ok, sub, np.inf)
        for i in range(len(idx)):
            cand = np.where(np.isfinite(sub[i]))[0]
            if len(cand) < max(ks):
                continue
            ordre = cand[np.argsort(sub[i, cand], kind="stable")]
            juste = (y[ordre] == y[i])
            for k in ks:
                res[k].append(juste[:k].mean())
            base.append(juste.mean())
            res["n_requetes"] += 1
    out = {f"P@{k}": (float(np.mean(res[k])) if res[k] else float("nan")) for k in ks}
    out["taux_de_base"] = float(np.mean(base)) if base else float("nan")
    out["n_requetes"] = res["n_requetes"]
    for k in ks:
        out[f"gain@{k}"] = out[f"P@{k}"] / out["taux_de_base"] if base else float("nan")
    return out


def masque_germline(va, vb):
    """Paires a gene V alpha ET beta identiques."""
    return (va[:, None] == va[None, :]) & (vb[:, None] == vb[None, :])


def fusion_de_rangs(mats, poids=None):
    """Fusion par rang moyen, chaque matrice etant remplacee par le rang de ses voisins."""
    poids = poids or [1.0] * len(mats)
    acc = np.zeros_like(mats[0])
    for w, M in zip(poids, mats):
        R = np.argsort(np.argsort(M, axis=1, kind="stable"), axis=1).astype(np.float32)
        acc += w * (R + R.T) / 2.0
    return acc


def masque_hors_famille(va, vb):
    """Paires dont les DEUX genes V different : la germline ne peut plus servir d'indice.

    C'est le regime ou une convergence de FORME, si elle existe, doit se voir seule.
    """
    return (va[:, None] != va[None, :]) & (vb[:, None] != vb[None, :])


def famille(genes):
    """Famille germinale : TRBV6-5 -> TRBV6, TRAV29/DV5 -> TRAV29.

    Le masque « gene V different » ne suffit pas : deux genes d'une meme famille portent des
    CDR1 et CDR2 quasi identiques, si bien qu'une metrique peut les exploiter et paraitre
    trouver une convergence de jonction alors qu'elle retrouve la famille.
    """
    import re
    return np.array([re.split(r"[-/]", g)[0] for g in genes])


def masque_hors_famille_stricte(va, vb):
    fa, fb = famille(va), famille(vb)
    return (fa[:, None] != fa[None, :]) & (fb[:, None] != fb[None, :])


def precision_par_requete(D, pmhc, groupe, k=10, masque_paires=None):
    """Comme precision_at_k mais rend le vecteur par requete, et l'indice de la requete.

    Necessaire pour comparer deux methodes SUR LES MEMES REQUETES : le bootstrap apparie qui
    en decoule est bien plus serre qu'un bootstrap sur deux echantillons independants.
    """
    n = len(pmhc)
    idx_out, val = [], []
    for g in np.unique(groupe):
        idx = np.where(groupe == g)[0]
        if len(idx) < 3:
            continue
        sub = D[np.ix_(idx, idx)].copy()
        y = pmhc[idx]
        ok = np.ones_like(sub, dtype=bool) if masque_paires is None \
            else masque_paires[np.ix_(idx, idx)].copy()
        np.fill_diagonal(ok, False)
        sub = np.where(ok, sub, np.inf)
        for i in range(len(idx)):
            cand = np.where(np.isfinite(sub[i]))[0]
            if len(cand) < k:
                continue
            ordre = cand[np.argsort(sub[i, cand], kind="stable")][:k]
            idx_out.append(idx[i]); val.append(float((y[ordre] == y[i]).mean()))
    return np.array(idx_out), np.array(val)


def bootstrap_apparie(v_ref, v_test, n=2000, graine=20260825):
    """IC a 95 pour cent de la difference moyenne, requetes retirees avec remise."""
    rng = np.random.default_rng(graine)
    d = v_test - v_ref
    tirages = rng.integers(0, len(d), (n, len(d)))
    m = d[tirages].mean(axis=1)
    return float(d.mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def echelle_locale(D, k=20):
    """Mise a l'echelle locale de Zelnik-Manor et Perona : d'(i,j) = d(i,j) / sqrt(s_i s_j),
    ou s_i est la distance au k-ieme voisin. Corrige les densites inegales, qui font qu'un TCR
    situe dans une region dense attire tout le monde."""
    Dm = D.copy(); np.fill_diagonal(Dm, np.inf)
    s = np.sort(Dm, axis=1)[:, k - 1]
    s = np.maximum(s, 1e-6)
    return D / np.sqrt(np.outer(s, s))


def gain_macro(D, pmhc, groupe, k=10, masque_paires=None, n_boot=2000, graine=20260825):
    """Gain moyenne PAR BLOC (pMHC x donneur), et non par requete.

    Pourquoi. Dans ce corpus un seul bloc (KLGGALQAK chez s4) apporte 1 050 requetes dont le
    taux de base vaut deja 0,934 : il ne peut rien montrer, et il ecrase la moyenne par requete.
    Le gain macro donne le meme poids a chaque bloc, donc au bloc qui discrimine.
    """
    idx, v = precision_par_requete(D, pmhc, groupe, k=k, masque_paires=masque_paires)
    base = np.empty(len(idx))
    for r, i in enumerate(idx):
        c = np.where(masque_paires[i] & (groupe == groupe[i]))[0] if masque_paires is not None \
            else np.where(groupe == groupe[i])[0]
        c = c[c != i]
        base[r] = (pmhc[c] == pmhc[i]).mean()
    cle = np.array([f"{a}|{b}" for a, b in zip(pmhc[idx], groupe[idx])])
    blocs = [b for b in np.unique(cle) if (cle == b).sum() >= 40]
    par_bloc = {b: (v[cle == b], base[cle == b]) for b in blocs}
    g = float(np.mean([vv.mean() / max(bb.mean(), 1e-9) for vv, bb in par_bloc.values()]))
    rng = np.random.default_rng(graine)
    tir = np.empty(n_boot)
    for t in range(n_boot):
        tir[t] = np.mean([vv[rng.integers(0, len(vv), len(vv))].mean() / max(bb.mean(), 1e-9)
                          for vv, bb in par_bloc.values()])
    return g, float(np.percentile(tir, 2.5)), float(np.percentile(tir, 97.5)), \
        {b: float(vv.mean() / max(bb.mean(), 1e-9)) for b, (vv, bb) in par_bloc.items()}, idx, v, base
