"""The three figures of the short methods note, at journal dimensions.

Figure 1  the phenomenon, the correction, and what it buys on a public benchmark.
Figure 2  what the scale is, and what buys as much without it.
Figure 3  where the result holds: twenty-six reference sets, then the single-chain regime.

Everything about size, font, colour and the three plotting idioms lives in style.py; read its
docstring first. Inputs are the committed tables in ../analysis/tables/, the bootstrap draws in
../analysis/draws/ written by tour35_tirages.py, and a small number of scalars transcribed from a
log in ../analysis/logs/, each with the log named beside it.
"""
import numpy as np
import pandas as pd

from style import (BLEU, VERMILLON, VERT, ORANGE, VIOLET, GRIS, GRIS_CLAIR, TABLES,
                   grille, legende, titre, lettres, sauve,
                   courbe_concentration, demi_oeil, essaim, tirages)

CORPUS = ["dextramers", "VDJdb", "McPAS"]
# short forms, for the panels that carry three series per corpus and would collide
COURT = ["dextr.", "VDJdb", "McPAS"]
CLEFS = {"dextramers": "dextrameres", "VDJdb": "VDJdb", "McPAS": "McPAS"}


def barres(ax, valeurs, couleurs, etiquettes, ylabel, largeur=None):
    """Grouped bars, one group per corpus. valeurs: (n_series, n_groupes)."""
    v = np.asarray(valeurs, dtype=float)
    n, g = v.shape
    largeur = largeur or 0.78 / n
    x = np.arange(g)
    for i in range(n):
        ax.bar(x + (i - (n - 1) / 2) * largeur, v[i], largeur, color=couleurs[i], linewidth=0)
    ax.set_xticks(x); ax.set_xticklabels(etiquettes)
    ax.set_ylabel(ylabel)


# ==================================================================== figure 1
def figure1():
    fig, ax, leg = grille(3, 3, 172, ratios=[1.0, 1.0, 1.0])

    # --- A, the occurrence count itself
    brut = np.load(TABLES.parent / "draws" / "n10_dextrameres_apparie_brut.npy")
    corr = np.load(TABLES.parent / "draws" / "n10_dextrameres_apparie_corrige.npy")
    b = np.arange(0, 70, 2)
    ax[0, 0].hist(brut, bins=b, color=GRIS, linewidth=0)
    ax[0, 0].hist(corr, bins=b, color=BLEU, alpha=.80, linewidth=0)
    ax[0, 0].set_yscale("log")
    ax[0, 0].set_yticks([1, 10, 100, 1000], ["1", "10", "100", "1000"])
    ax[0, 0].minorticks_off()
    ax[0, 0].axvline(10, color="k", lw=.7, ls=":")
    ax[0, 0].annotate("a hub-free space\nwould centre here", (12.5, 2.2))
    ax[0, 0].set_xlabel("N10, times a receptor is retrieved")
    ax[0, 0].set_ylabel("receptors (log)")
    titre(ax[0, 0], "dextramer corpus")

    # --- B and C, what "a few take everything" means, and how far it is undone
    for j, nom in enumerate(("dextrameres", "VDJdb")):
        a = ax[0, j + 1]
        courbe_concentration(a, [
            ("TCRdist", np.load(TABLES.parent / "draws" / f"n10_{nom}_apparie_brut.npy"), GRIS),
            ("corrected", np.load(TABLES.parent / "draws" / f"n10_{nom}_apparie_corrige.npy"), BLEU)],
            ylabel="cumulative share of retrievals" if j == 0 else "")
        titre(a, "dextramers" if j == 0 else "VDJdb")
    legende(leg[0], [("-", GRIS, "TCRdist"), ("-", BLEU, "+ scale correction"),
                     ("-", "k", "hub-free reference", ":")], titre="the space")

    # --- D and E, the diagnostic replicates. tour18.log and tour22.log
    barres(ax[1, 0], [[1.2573, 1.3250, 1.4955], [0.2472, 0.3090, 0.1347]], [GRIS, BLEU],
           CORPUS, "skewness of N10")
    titre(ax[1, 0], "hub structure")
    barres(ax[1, 1], [[100 * 178 / 5722, 100 * 343 / 10214, 100 * 13 / 543],
                      [100 * 13 / 5722, 100 * 22 / 10214, 100 * 2 / 543]], [GRIS, BLEU],
           CORPUS, "% of corpus never retrieved")
    titre(ax[1, 1], "unreachable receptors")

    # --- F, the retrieval benefit, as the bootstrap distribution
    demi_oeil(ax[1, 2], [(c, tirages(f"delta_{CLEFS[c]}_apparie"), BLEU) for c in CORPUS],
              xlabel="delta on macro gain at P@10")
    titre(ax[1, 2], "what it buys")
    legende(leg[1], [("s", GRIS, "TCRdist"), ("s", BLEU, "+ scale correction"),
                     ("s", VERMILLON, "draws below zero")], titre="the correction")

    # --- G and H, depth and tuning. tour18.log
    prof = [1, 5, 10, 25, 50]
    par_prof = {"dextramers": ([1.9678, 1.5182, 1.3720, 1.2758, 1.1865],
                               [2.5296, 1.9133, 1.6178, 1.5305, 1.4490]),
                "VDJdb": ([1.5511, 1.5086, 1.4305, 1.3123, 1.2379],
                          [1.6623, 1.6507, 1.5516, 1.4377, 1.3914])}
    for nom, ls in (("dextramers", "-"), ("VDJdb", "--")):
        r, c = par_prof[nom]
        ax[2, 0].plot(prof, r, color=GRIS, ls=ls, marker="o", ms=2.6, lw=1.1)
        ax[2, 0].plot(prof, c, color=BLEU, ls=ls, marker="o", ms=2.6, lw=1.1)
    ax[2, 0].axhline(1, color="k", lw=.6)
    ax[2, 0].set_xscale("log"); ax[2, 0].set_xticks(prof); ax[2, 0].set_xticklabels(prof)
    ax[2, 0].minorticks_off()
    ax[2, 0].set_xlabel("depth k"); ax[2, 0].set_ylabel("macro gain (P@k / base rate)")
    titre(ax[2, 0], "at every depth")

    ks = [5, 10, 20, 40, 80, 160]
    sens = {"dextramers": [1.6350, 1.6008, 1.6178, 1.6721, 1.6569, 1.6220],
            "VDJdb": [1.4882, 1.5360, 1.5516, 1.5857, 1.5916, 1.5902]}
    ref = {"dextramers": 1.3720, "VDJdb": 1.4305}
    for nom, ls in (("dextramers", "-"), ("VDJdb", "--")):
        ax[2, 1].plot(ks, sens[nom], color=BLEU, ls=ls, marker="o", ms=2.6, lw=1.1)
        ax[2, 1].axhline(ref[nom], color=GRIS, ls=ls, lw=.9)
    ax[2, 1].set_xscale("log"); ax[2, 1].set_xticks(ks); ax[2, 1].set_xticklabels(ks)
    ax[2, 1].minorticks_off()
    ax[2, 1].annotate("TCRdist, dextramers", (5.2, ref["dextramers"] + .004), color=GRIS)
    ax[2, 1].annotate("TCRdist, VDJdb", (5.2, ref["VDJdb"] + .004), color=GRIS)
    ax[2, 1].set_ylim(1.340, None)
    ax[2, 1].set_xlabel("k of the local scaling"); ax[2, 1].set_ylabel("macro gain at P@10")
    titre(ax[2, 1], "no tuning is doing the work")

    # --- I, the benchmark, epitope by epitope
    t28 = pd.read_csv(TABLES / "tour28_immrep_multi.csv")
    noms = [("TCRdist (cadre IMGT)", "TCRdist"), ("CDR3 Levenshtein a+b", "CDR3 Lev."),
            ("SCEPTR", "SCEPTR")]
    for j, (col, _) in enumerate(noms):
        a, c = t28[f"{col} brut"].values, t28[f"{col} corrige"].values
        x0, x1 = j * 1.5, j * 1.5 + .60
        for u, w in zip(a, c):
            ax[2, 2].plot([x0, x1], [u, w], "-", color=BLEU if w > u else VERMILLON,
                          lw=.6, alpha=.55)
        ax[2, 2].plot([x0, x1], [a.mean(), c.mean()], "-o", color="k", lw=1.5, ms=3, zorder=5)
    ax[2, 2].set_xticks([j * 1.5 + .30 for j in range(3)])
    ax[2, 2].set_xticklabels([l for _, l in noms])
    ax[2, 2].set_ylabel("micro-AUC per epitope")
    titre(ax[2, 2], "raw to corrected, 17 epitopes")
    legende(leg[2], [("-", GRIS, "TCRdist"), ("-", BLEU, "+ scale correction"),
                     ("-", "k", "dextramers"), ("-", "k", "VDJdb", "--"),
                     ("o", "k", "mean over epitopes"), ("-", VERMILLON, "epitope that loses")],
            titre="lines (G, H, I)")

    lettres(fig, ax)
    sauve(fig, "note_fig1_diagnostic")


# ==================================================================== figure 2
def figure2():
    fig, ax, leg = grille(2, 3, 128, ratios=[1.0, 0.82, 0.98])

    # --- A and B, the rival scales. tour31
    rivales = [("neighbourhood scale", "sigma", BLEU),
               ("CDR3 length", "longueur_seule", ORANGE),
               ("scale, residual", "sigma_RESIDUELLE", VERT),
               ("Pgen", "Pgen_seul", VIOLET)]
    for j, nom in enumerate(("dextrameres", "VDJdb")):
        demi_oeil(ax[0, j], [(l, tirages(f"ech_{nom}_{k}"), c) for l, k, c in rivales],
                  xlabel="delta on macro gain at P@10")
        if j:
            ax[0, j].set_yticklabels([])
        titre(ax[0, j], "dextramers" if j == 0 else "VDJdb")

    # --- C, the same four on the public benchmark
    t31 = pd.read_csv(TABLES / "tour31_pgen_vs_sigma.csv")
    u = t31[t31.corpus == "IMMREP22"].set_index("echelle")
    cle31 = {"sigma": "sigma", "longueur_seule": "longueur seule",
             "sigma_RESIDUELLE": "sigma RESIDUELLE", "Pgen_seul": "Pgen seul"}
    y = -np.arange(len(rivales))
    for i, (l, k, c) in enumerate(rivales):
        r = u.loc[cle31[k]]
        ax[0, 2].barh(y[i], r.delta, .55, color=c, linewidth=0)
        ax[0, 2].annotate(f"{r.delta:+.4f}\np = {r.p:.2g}", (max(r.delta, 0), y[i]),
                          xytext=(3, 0), textcoords="offset points", va="center")
    ax[0, 2].axvline(0, color="k", lw=.7)
    ax[0, 2].set_yticks(y); ax[0, 2].set_yticklabels([])
    ax[0, 2].set_ylim(y.min() - .6, y.max() + .6)
    ax[0, 2].tick_params(axis="y", length=0); ax[0, 2].spines["left"].set_visible(False)
    ax[0, 2].set_xlim(-0.004, 0.062)
    ax[0, 2].set_xlabel("delta on micro-AUC")
    titre(ax[0, 2], "IMMREP22, inductive")
    legende(leg[0], [("s", BLEU, "neighbourhood scale"), ("s", ORANGE, "CDR3 length alone"),
                     ("s", VERT, "scale, length and Pgen\nregressed out"),
                     ("s", VIOLET, "generation probability\nalone"),
                     ("s", VERMILLON, "fill below zero")], titre="scale (A, B, C)")

    # --- D, the neighbouring corrections. tour24, draws from tour35
    voisines = [("local scaling", "echelle", BLEU),
                ("candidate side", "candidat", VERT),
                ("NICDM", "nicdm", ORANGE),
                ("mutual proximity", "proximite", VIOLET),
                ("global scaling", "globale", GRIS)]
    demi_oeil(ax[1, 0], [(l, tirages(f"alt_VDJdb_{k}"), c) for l, k, c in voisines],
              xlabel="delta on macro gain at P@10")
    titre(ax[1, 0], "three corrections, one effect")

    # --- E, and what the macro measure does NOT separate. The axes are linear here: the earlier
    # version was symlog to 200 because its control row carried a skewness of +31.9, and that row
    # was an all-zero matrix rather than a rescaled distance (ERRATA.md, tour 36).
    t24 = pd.read_csv(TABLES / "tour24_alternatives.csv").set_index(["corpus", "methode"])
    pts = [("TCRdist", "TCRdist", "k", (-7, 3), "right"),
           ("echelle locale k=20", "local scaling", BLEU, (6, 6), "left"),
           ("NICDM k=20", "NICDM", ORANGE, (7, -3), "left"),
           ("proximite mutuelle", "mutual proximity", VIOLET, (6, -11), "left"),
           ("TEMOIN echelle globale", "global scaling", GRIS, (0, -13), "center")]
    for m, lab, c, off, al in pts:
        for corp, mk in (("dextrameres ITRAP", "o"), ("VDJdb", "s")):
            r = t24.loc[(corp, m)]
            ax[1, 1].plot(r.asymetrie, r.delta, mk, color=c, ms=3.6)
        r = t24.loc[("VDJdb", m)]
        ax[1, 1].annotate(lab, (r.asymetrie, r.delta), textcoords="offset points", xytext=off,
                          color=c, ha=al)
    ax[1, 1].axhline(0, color="k", lw=.6)
    ax[1, 1].axvspan(0.9, 1.55, color=GRIS, alpha=.10, linewidth=0)
    ax[1, 1].annotate("hub structure\nleft in place", (1.52, 0.245), color=GRIS,
                      ha="right", va="top")
    ax[1, 1].set_xlim(0.0, 1.55); ax[1, 1].set_ylim(-0.025, 0.285)
    ax[1, 1].set_xlabel("skewness of N10 after the transform")
    ax[1, 1].set_ylabel("delta on macro gain")
    titre(ax[1, 1], "the macro gain is indifferent")

    # --- F, the scale is not an enrichment ratio. tour33c
    t33 = pd.read_csv(TABLES / "tour33c_composante.csv")
    ren = {"s du corpus": "corpus scale", "s du fond": "background",
           "COMMUN (part ajustee par le fond)": "shared",
           "PROPRE au corpus (residu, b ajuste)": "residual"}
    ren_i = {"s du corpus": "corpus scale", "s du fond": "background",
             "COMMUN": "shared", "PROPRE au corpus": "residual"}
    lignes = list(ren.values())
    coul = [BLEU, VERT, ORANGE, VERMILLON]
    y = -np.arange(len(lignes))
    for corp, dec, hach in (("VDJdb", -0.19, None), ("IMMREP22", 0.19, "///")):
        v = t33[t33.corpus == corp]
        cle = v.echelle.map(ren if corp == "VDJdb" else ren_i)
        d = dict(zip(cle, v.delta))
        # IMMREP is a micro-AUC delta, an order of magnitude smaller; a shared axis would flatten
        # it, so it is drawn on its own scale and the axis says so
        ech = 1.0 if corp == "VDJdb" else 4.0
        for i, l in enumerate(lignes):
            ax[1, 2].barh(y[i] + dec, d[l] * ech, .34, color=coul[i], hatch=hach, linewidth=0)
    ax[1, 2].axvline(0, color="k", lw=.7)
    ax[1, 2].set_yticks(y); ax[1, 2].set_yticklabels(lignes)
    ax[1, 2].set_ylim(y.min() - .6, y.max() + .6)
    ax[1, 2].tick_params(axis="y", length=0); ax[1, 2].spines["left"].set_visible(False)
    ax[1, 2].set_xlabel("delta on macro gain, VDJdb\n(hatched: 4x micro-AUC, IMMREP22)")
    titre(ax[1, 2], "the shared part carries it")
    legende(leg[1], [("s", BLEU, "corpus scale"), ("s", VERT, "external background scale"),
                     ("s", ORANGE, "part the two share"), ("s", VERMILLON, "corpus-only residual"),
                     ("o", "k", "dextramers (E)"), ("s", "k", "VDJdb (E)")],
            titre="component (F)")

    lettres(fig, ax)
    sauve(fig, "note_fig2_echelle")


# ==================================================================== figure 3
FAMILLES = {"complet": "full set", "controles,": "random subsets",
            "un seul": "one donor", "OLGA": "synthetic", "TEMOIN": "hostile controls"}


def famille(f):
    if "complet" in f:
        return "full set"
    if f.startswith("controles,"):
        return "random subsets"
    if f.startswith("un seul"):
        return "one donor"
    if f.startswith("OLGA"):
        return "synthetic"
    return "hostile controls"


def figure3():
    fig, ax, leg = grille(3, 3, 172, ratios=[1.0, 1.0, 1.0])
    ordre = ["full set", "random subsets", "one donor", "synthetic", "hostile controls"]

    # --- A and B, twenty-six reference sets
    t30 = pd.read_csv(TABLES / "tour30_fonds_multiples.csv")
    t30 = t30.assign(fam=t30.fond.map(famille))
    for j, corp in enumerate(("dextrameres", "VDJdb")):
        u = t30[t30.corpus == corp]
        groupes = [(f, [(r.delta, VERMILLON if f == "hostile controls" else BLEU)
                        for r in u[u.fam == f].itertuples()]) for f in ordre]
        essaim(ax[0, j], groupes, xlabel="delta on macro gain at P@10")
        if j:
            ax[0, j].set_yticklabels([])
        titre(ax[0, j], "dextramers" if j == 0 else "VDJdb")

    # --- C, the five that were also scored on the benchmark
    e = t30[t30.corpus == "IMMREP22"].sort_values("auc")
    y = np.arange(len(e))
    ax[0, 2].barh(y, e.auc - 0.8091, .6,
                  color=[VERMILLON if famille(f) == "hostile controls" else BLEU for f in e.fond],
                  left=0.8091, linewidth=0)
    ax[0, 2].axvline(0.8091, color="k", lw=.8, ls="--")
    court = {"controles, complet (14 963)": "full set", "OLGA synthetique, avant selection": "synthetic",
             "controles, 1000 tires (tirage 1)": "1,000 drawn",
             "TEMOIN chaines reappariees au hasard": "re-paired chains",
             "TEMOIN fond ENRICHI (McPAS, 543)": "enriched (McPAS)"}
    ax[0, 2].set_yticks(y); ax[0, 2].set_yticklabels([court[f] for f in e.fond])
    for i, (a, f) in enumerate(zip(e.auc, e.fond)):
        ax[0, 2].annotate(f"{a:.4f}", (a, i), xytext=(3, 0), textcoords="offset points",
                          va="center")
    ax[0, 2].set_xlim(0.800, 0.858)
    ax[0, 2].tick_params(axis="y", length=0); ax[0, 2].spines["left"].set_visible(False)
    ax[0, 2].set_xlabel("mean micro-AUC (raw 0.8091, dashed)")
    titre(ax[0, 2], "IMMREP22, five of them scored")
    legende(leg[0], [("s", BLEU, "genuine reference set"), ("s", VERMILLON, "hostile control"),
                     ("-", GRIS, "range of the family")], titre="reference set")

    # --- D and E, the diagnostic on the single chain
    for j, nom in enumerate(("dextrameres", "VDJdb")):
        a = ax[1, j]
        courbe_concentration(a, [
            ("TCRdist, beta", np.load(TABLES.parent / "draws" / f"n10_{nom}_beta_brut.npy"), GRIS),
            ("corrected", np.load(TABLES.parent / "draws" / f"n10_{nom}_beta_corrige.npy"), BLEU)],
            ylabel="cumulative share of retrievals" if j == 0 else "")
        titre(a, ("dextramers" if j == 0 else "VDJdb") + ", beta only")

    # --- F, and the same in one number. tour34.log
    asym = {"paired": [1.2860, 1.3319, 1.4874], "beta, raw": [8.3377, 2.5287, 1.7716],
            "beta, dedup.": [0.7857, 0.8993, 0.9133]}
    apres = {"paired": [0.2540, 0.3097, 0.1392], "beta, raw": [9.3480, 3.3127, 0.4126],
             "beta, dedup.": [0.0706, 0.1264, 0.1074]}
    coul = {"paired": BLEU, "beta, raw": VERMILLON, "beta, dedup.": VERT}
    x = np.arange(3); w = 0.26
    for i, r in enumerate(asym):
        xx = x + (i - 1) * w
        ax[1, 2].bar(xx, asym[r], w, color=coul[r], alpha=.35, linewidth=0)
        ax[1, 2].bar(xx, apres[r], w * .5, color=coul[r], linewidth=0)
    ax[1, 2].set_yscale("log")
    ax[1, 2].set_yticks([0.1, 1, 10], ["0.1", "1", "10"]); ax[1, 2].minorticks_off()
    ax[1, 2].axhline(1.0, color=GRIS, lw=.6, ls=":")
    ax[1, 2].set_xticks(x); ax[1, 2].set_xticklabels(COURT)
    ax[1, 2].set_ylabel("skewness of N10 (log)")
    titre(ax[1, 2], "pale: raw, solid: corrected")
    legende(leg[1], [("s", coul[r], r) for r in asym], titre="regime")

    # --- G, but the retrieval benefit does not carry over
    demi_oeil(ax[2, 0],
              [(f"{c}, {r}", tirages(f"delta_{CLEFS[c]}_{k}"), coul["paired" if k == "apparie" else "beta, dedup."])
               for c in CORPUS for r, k in (("paired", "apparie"), ("beta", "beta"))],
              xlabel="delta on macro gain at P@10", hauteur=0.72)
    titre(ax[2, 0], "the benefit does not carry over")

    # --- H, and the benchmark says the same
    t34 = pd.read_csv(TABLES / "tour34_immrep.csv")
    for i, (r, c) in enumerate((("apparie", BLEU), ("beta", VERT))):
        brut, corr = t34[f"{r}_brut"].values, t34[f"{r}_corrige"].values
        x0, x1 = i * 1.4, i * 1.4 + .58
        for u, v in zip(brut, corr):
            ax[2, 1].plot([x0, x1], [u, v], "-", color=c if v > u else VERMILLON, lw=.6, alpha=.55)
        ax[2, 1].plot([x0, x1], [brut.mean(), corr.mean()], "-o", color="k", lw=1.5, ms=3, zorder=5)
        ax[2, 1].annotate(f"{corr.mean():.4f}", (x1, corr.mean()), xytext=(3, 0),
                          textcoords="offset points", va="center")
    ax[2, 1].set_xlim(-.15, 2.35)
    ax[2, 1].set_xticks([i * 1.4 + .29 for i in range(2)])
    ax[2, 1].set_xticklabels(["paired", "beta only"])
    ax[2, 1].set_ylabel("micro-AUC per epitope")
    titre(ax[2, 1], "IMMREP22, raw to corrected")

    # --- I, why the raw beta arm cannot be read. tour34.log
    jamais = {"paired": [100 * 178 / 5722, 100 * 345 / 10214, 100 * 13 / 543],
              "beta, raw": [100 * 797 / 5722, 100 * 570 / 10214, 100 * 18 / 543],
              "beta, dedup.": [100 * 105 / 3851, 100 * 293 / 8994, 100 * 8 / 480]}
    apres_j = {"paired": [100 * 13 / 5722, 100 * 23 / 10214, 100 * 2 / 543],
               "beta, raw": [100 * 666 / 5722, 100 * 261 / 10214, 100 * 9 / 543],
               "beta, dedup.": [100 * 9 / 3851, 100 * 12 / 8994, 100 * 1 / 480]}
    for i, r in enumerate(jamais):
        xx = x + (i - 1) * w
        ax[2, 2].bar(xx, jamais[r], w, color=coul[r], alpha=.35, linewidth=0)
        ax[2, 2].bar(xx, apres_j[r], w * .5, color=coul[r], linewidth=0)
    ax[2, 2].set_xticks(x); ax[2, 2].set_xticklabels(COURT)
    ax[2, 2].set_ylabel("% of corpus never retrieved")
    titre(ax[2, 2], "duplicate betas leave a floor")
    legende(leg[2], [("s", BLEU, "paired"), ("s", VERT, "beta, deduplicated"),
                     ("s", VERMILLON, "beta, raw"), ("s", GRIS_CLAIR, "pale: before"),
                     ("s", GRIS, "solid: after")], titre="regime")

    lettres(fig, ax)
    sauve(fig, "note_fig3_portee")


if __name__ == "__main__":
    figure1(); figure2(); figure3()
