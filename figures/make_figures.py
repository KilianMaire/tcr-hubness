"""The seven figures of the long report, restyled onto the shared style module.

These are the slide-sized figures: the deck in make_slides.py reads them one at a time, so they
stay separate rather than being folded into the note's three 3x3 panels. Everything about size,
font, colour and the plotting idioms comes from style.py; read its docstring first.

Numbers are transcribed from a log in ../analysis/logs/ or read from ../analysis/tables/, and the
source is named beside each block. Bootstrap draws come from ../analysis/draws/, written by
tour35_tirages.py.
"""
import numpy as np
import pandas as pd

from style import (BLEU, VERMILLON, VERT, ORANGE, VIOLET, GRIS, TABLES, TIRAGES,
                   grille, legende, titre, lettres, sauve, ticks_symlog,
                   courbe_concentration, demi_oeil, essaim, tirages)

CORPUS = ["dextramers", "VDJdb", "McPAS"]
CLEFS = {"dextramers": "dextrameres", "VDJdb": "VDJdb", "McPAS": "McPAS"}


def n10(nom, etat):
    return np.load(TIRAGES / f"n10_{nom}_apparie_{etat}.npy")


def pente(ax, series, positions=None, largeur=.60, ecart=1.5):
    """Slope chart: one line per epitope, raw on the left and corrected on the right.

    series: (label, raw, corrected). The mean is drawn in black on top.
    """
    ticks = []
    for j, (lab, a, b) in enumerate(series):
        x0 = (positions[j] if positions else j * ecart)
        x1 = x0 + largeur
        for u, v in zip(a, b):
            ax.plot([x0, x1], [u, v], "-", color=BLEU if v > u else VERMILLON, lw=.6, alpha=.55)
        ax.plot([x0, x1], [np.mean(a), np.mean(b)], "-o", color="k", lw=1.5, ms=3, zorder=5)
        ticks.append(x0 + largeur / 2)
    ax.set_xticks(ticks); ax.set_xticklabels([s[0] for s in series])
    return ticks


# ---------------------------------------------------------------- figure 1: the pathology
def figure1():
    fig, ax, leg = grille(2, 3, 116)

    b = np.arange(0, 70, 2)
    ax[0, 0].hist(n10("dextrameres", "brut"), bins=b, color=GRIS, linewidth=0)
    ax[0, 0].hist(n10("dextrameres", "corrige"), bins=b, color=BLEU, alpha=.80, linewidth=0)
    ax[0, 0].set_yscale("log")
    ax[0, 0].set_yticks([1, 10, 100, 1000], ["1", "10", "100", "1000"]); ax[0, 0].minorticks_off()
    ax[0, 0].axvline(10, color="k", lw=.7, ls=":")
    ax[0, 0].set_xlabel("N10, times retrieved as a neighbour")
    ax[0, 0].set_ylabel("receptors (log)")
    titre(ax[0, 0], "the occurrence count")

    for j, nom in enumerate(("dextrameres", "VDJdb")):
        courbe_concentration(ax[0, j + 1], [("TCRdist", n10(nom, "brut"), GRIS),
                                            ("corrected", n10(nom, "corrige"), BLEU)],
                             ylabel="cumulative share of retrievals" if j == 0 else "")
        titre(ax[0, j + 1], "a few take everything: " + ("dextramers" if j == 0 else "VDJdb"))
    legende(leg[0], [("-", GRIS, "TCRdist"), ("-", BLEU, "+ local scaling"),
                     ("-", "k", "hub-free reference", ":")], titre="the space")

    # tour18.log for the skewness, tour22.log for McPAS
    x = np.arange(3); w = .36
    for a_, av, ap, ylab, t in ((ax[1, 0], [1.2573, 1.3250, 1.4955], [0.2472, 0.3090, 0.1347],
                                 "skewness of N10", "and it replicates"),
                                (ax[1, 1], [100 * 178 / 5722, 100 * 343 / 10214, 100 * 13 / 543],
                                 [100 * 13 / 5722, 100 * 22 / 10214, 100 * 2 / 543],
                                 "% never retrieved", "and the anti-hubs come back")):
        a_.bar(x - w / 2, av, w, color=GRIS, linewidth=0)
        a_.bar(x + w / 2, ap, w, color=BLEU, linewidth=0)
        a_.set_xticks(x); a_.set_xticklabels(CORPUS)
        a_.set_ylabel(ylab); titre(a_, t)

    demi_oeil(ax[1, 2], [(c, tirages(f"delta_{CLEFS[c]}_apparie"), BLEU) for c in CORPUS],
              xlabel="delta on macro gain at P@10")
    titre(ax[1, 2], "and retrieval improves")
    legende(leg[1], [("s", GRIS, "TCRdist"), ("s", BLEU, "+ local scaling"),
                     ("s", VERMILLON, "draws below zero")], titre="the correction")
    lettres(fig, ax)
    sauve(fig, "fig1_hubness")


# ------------------------------------------------------- figure 2: what it buys in retrieval
def figure2():
    fig, ax, leg = grille(1, 3, 62)
    # tour18.log, "gain macro par profondeur" and "sensibilite au reglage k"
    prof = [1, 5, 10, 25, 50]
    par_prof = {"dextramers": ([1.9678, 1.5182, 1.3720, 1.2758, 1.1865],
                               [2.5296, 1.9133, 1.6178, 1.5305, 1.4490]),
                "VDJdb": ([1.5511, 1.5086, 1.4305, 1.3123, 1.2379],
                          [1.6623, 1.6507, 1.5516, 1.4377, 1.3914])}
    for nom, ls in (("dextramers", "-"), ("VDJdb", "--")):
        r, c = par_prof[nom]
        ax[0, 0].plot(prof, r, color=GRIS, ls=ls, marker="o", ms=2.6, lw=1.1)
        ax[0, 0].plot(prof, c, color=BLEU, ls=ls, marker="o", ms=2.6, lw=1.1)
    ax[0, 0].axhline(1, color="k", lw=.6)
    ax[0, 0].set_xscale("log"); ax[0, 0].set_xticks(prof); ax[0, 0].set_xticklabels(prof)
    ax[0, 0].minorticks_off()
    ax[0, 0].set_xlabel("depth k"); ax[0, 0].set_ylabel("macro gain (P@k / base rate)")
    titre(ax[0, 0], "at every depth")

    ks = [5, 10, 20, 40, 80, 160]
    sens = {"dextramers": [1.6350, 1.6008, 1.6178, 1.6721, 1.6569, 1.6220],
            "VDJdb": [1.4882, 1.5360, 1.5516, 1.5857, 1.5916, 1.5902]}
    ref = {"dextramers": 1.3720, "VDJdb": 1.4305}
    for nom, ls in (("dextramers", "-"), ("VDJdb", "--")):
        ax[0, 1].plot(ks, sens[nom], color=BLEU, ls=ls, marker="o", ms=2.6, lw=1.1)
        ax[0, 1].axhline(ref[nom], color=GRIS, ls=ls, lw=.9)
    ax[0, 1].set_xscale("log"); ax[0, 1].set_xticks(ks); ax[0, 1].set_xticklabels(ks)
    ax[0, 1].minorticks_off(); ax[0, 1].set_ylim(1.340, None)
    ax[0, 1].annotate("TCRdist, dextramers", (5.2, ref["dextramers"] + .004), color=GRIS)
    ax[0, 1].annotate("TCRdist, VDJdb", (5.2, ref["VDJdb"] + .004), color=GRIS)
    ax[0, 1].set_xlabel("k of the local scaling"); ax[0, 1].set_ylabel("macro gain at P@10")
    titre(ax[0, 1], "and no tuning is doing the work")

    demi_oeil(ax[0, 2], [(c, tirages(f"delta_{CLEFS[c]}_apparie"), BLEU) for c in CORPUS],
              xlabel="delta on macro gain at P@10")
    titre(ax[0, 2], "on three corpora")
    legende(leg[0], [("-", GRIS, "TCRdist"), ("-", BLEU, "+ local scaling"),
                     ("-", "k", "dextramers"), ("-", "k", "VDJdb", "--"),
                     ("s", VERMILLON, "draws below zero")], titre="key")
    lettres(fig, ax)
    sauve(fig, "fig2_retrieval")


# ------------------------------------------------------ figure 3: the published leaderboard
def figure3():
    d = pd.read_csv(TABLES / "tour23_immrep.csv")
    fig, ax, leg = grille(1, 2, 66, ratios=[1.0, 1.35])

    pente(ax[0, 0], [("TCRdist", d.auc_brut.values, d.auc_echelle.values)], largeur=.7)
    ax[0, 0].set_xlim(-.35, 1.05)
    ax[0, 0].set_xticks([0, .7]); ax[0, 0].set_xticklabels(["raw", "+ scaling"])
    ax[0, 0].set_ylabel("micro-AUC per epitope")
    titre(ax[0, 0], "17 epitopes, improved on 14")

    # IMMREP_2022 evaluation/microaucs.csv, _Average column
    board = [("tcrexab", .8473), ("TCRGP", .8468), ("ours, background sigma", .8457),
             ("tcrdist3", .8403), ("ours, corpus sigma", .8394), ("tcrexb", .8301),
             ("ours, raw distance", .8091), ("random", .4901)][::-1]
    noms = [b[0] for b in board]; vals = [b[1] for b in board]
    ax[0, 1].barh(np.arange(len(noms)), vals, .68, linewidth=0,
                  color=[BLEU if "ours" in n else GRIS for n in noms])
    ax[0, 1].set_yticks(np.arange(len(noms))); ax[0, 1].set_yticklabels(noms)
    ax[0, 1].tick_params(axis="y", length=0); ax[0, 1].spines["left"].set_visible(False)
    for i, v in enumerate(vals):
        ax[0, 1].annotate(f"{v:.4f}", (v, i), xytext=(3, 0), textcoords="offset points",
                          va="center")
    ax[0, 1].set_xlim(.45, .93)
    ax[0, 1].set_xlabel("mean micro-AUC (axis truncated at 0.45)")
    titre(ax[0, 1], "against the published board")
    legende(leg[0], [("-", BLEU, "epitope that gains"), ("-", VERMILLON, "epitope that loses"),
                     ("o", "k", "mean over epitopes"), ("s", BLEU, "this work")], titre="key")
    lettres(fig, ax)
    sauve(fig, "fig3_immrep")


# ------------------------------------------------------------- figure 4: the controls
def figure4():
    fig, ax, leg = grille(1, 3, 68, ratios=[1.0, 0.9, 1.25])

    # tour19.log, length matching. Intervals are in the log and in the note; the bars carry the
    # point estimate only, because no draws were persisted for this tour.
    lab = ["dextramers", "dextramers,\nlength matched", "VDJdb", "VDJdb,\nlength matched"]
    d = [.2457, .1110, .1211, .0584]
    ax[0, 0].bar(np.arange(4), d, .62, color=[BLEU, VERT, BLEU, VERT], linewidth=0)
    ax[0, 0].axhline(0, color="k", lw=.6)
    ax[0, 0].set_xticks(np.arange(4)); ax[0, 0].set_xticklabels(lab, rotation=20, ha="right")
    ax[0, 0].set_ylabel("delta on macro gain")
    titre(ax[0, 0], "length explains about half")

    # tour19.log, a naive length normalisation leaves the hubs in place
    noms = ["TCRdist", "by length", "local\nscaling"]
    x = np.arange(3); w = .36
    ax[0, 1].bar(x - w / 2, [1.2573, 1.1688, 0.2472], w, color=BLEU, linewidth=0)
    ax[0, 1].bar(x + w / 2, [1.3250, 1.2477, 0.3090], w, color=VIOLET, linewidth=0)
    ax[0, 1].set_xticks(x); ax[0, 1].set_xticklabels(noms)
    ax[0, 1].set_ylabel("skewness of N10")
    titre(ax[0, 1], "length alone does not fix it")

    t = pd.read_csv(TABLES / "tour20_generique.csv")
    t = t[t.corpus.str.contains("ITRAP")]
    ren = {"cadre IMGT / BLOSUM62 (= TCRdist)": "IMGT frame, BLOSUM62",
           "tcrdist3, implementation officielle": "tcrdist3, official",
           "tcrdist3 (implementation officielle)": "tcrdist3, official",
           "cadre IMGT / BLOSUM45": "IMGT frame, BLOSUM45",
           "cadre IMGT / PAM70": "IMGT frame, PAM70",
           "cadre IMGT / identite": "IMGT frame, identity",
           "poids de contact": "contact weights",
           "CDR3 seuls, Levenshtein": "CDR3 only, Levenshtein",
           "CDR3 seuls, cosinus de 3-mers": "CDR3 only, 3-mer cosine"}
    t = t.assign(nom=t.distance.map(ren).fillna(t.distance))
    fam = t.nom.str.startswith("CDR3 only")
    essaim(ax[0, 2], [("paired variable domain", [(v, BLEU) for v in t.delta[~fam]]),
                      ("CDR3 only", [(v, VERMILLON) for v in t.delta[fam]])],
           xlabel="delta on macro gain at P@10", largeur=.16)
    titre(ax[0, 2], "every base distance gains")
    legende(leg[0], [("s", BLEU, "dextramers"), ("s", VIOLET, "VDJdb"),
                     ("s", VERT, "length matched"), ("o", VERMILLON, "CDR3 only")], titre="key")
    lettres(fig, ax)
    sauve(fig, "fig4_controls")


def figure5():
    """Alternative hubness reductions, a global-scale control, and a learned representation."""
    t24 = pd.read_csv(TABLES / "tour24_alternatives.csv")
    t25 = pd.read_csv(TABLES / "tour25_sceptr.csv")
    fig, ax, leg = grille(1, 3, 66, ratios=[1.20, 1.0, 0.75])

    voisines = [("local scaling", "echelle", BLEU), ("candidate side only", "candidat", VERT),
                ("NICDM", "nicdm", ORANGE), ("mutual proximity", "proximite", VIOLET),
                ("global scaling (control)", "globale", GRIS)]
    demi_oeil(ax[0, 0], [(l, tirages(f"alt_VDJdb_{k}"), c) for l, k, c in voisines],
              xlabel="delta on macro gain at P@10")
    ax[0, 0].set_xlim(-0.05, 0.30)
    titre(ax[0, 0], "three corrections, one effect (VDJdb)")

    u = t24.set_index(["corpus", "methode"])
    # Linear axes here: the earlier version was symlog to 200 because its control row carried a
    # skewness of +31.9, and that row was an all-zero matrix (ERRATA.md, tour 36).
    pts = [("TCRdist", "TCRdist", "k", (-7, 3), "right"),
           ("echelle locale k=20", "local scaling", BLEU, (6, 6), "left"),
           ("NICDM k=20", "NICDM", ORANGE, (7, -3), "left"),
           ("proximite mutuelle", "mutual proximity", VIOLET, (6, -11), "left"),
           ("TEMOIN echelle globale", "global scaling", GRIS, (0, -13), "center")]
    for m, lab, c, off, al in pts:
        for corp, mk in (("dextrameres ITRAP", "o"), ("VDJdb", "s")):
            r = u.loc[(corp, m)]
            ax[0, 1].plot(r.asymetrie, r.delta, mk, color=c, ms=3.6)
        r = u.loc[("VDJdb", m)]
        ax[0, 1].annotate(lab, (r.asymetrie, r.delta), textcoords="offset points", xytext=off,
                          color=c, ha=al)
    ax[0, 1].axhline(0, color="k", lw=.6)
    ax[0, 1].axvspan(0.9, 1.55, color=GRIS, alpha=.10, linewidth=0)
    ax[0, 1].annotate("hub structure\nleft in place", (1.52, 0.245), color=GRIS,
                      ha="right", va="top")
    ax[0, 1].set_xlim(0.0, 1.55); ax[0, 1].set_ylim(-0.025, 0.285)
    ax[0, 1].set_xlabel("skewness of N10 after the transform")
    ax[0, 1].set_ylabel("delta on macro gain")
    titre(ax[0, 1], "the macro gain is indifferent")

    x = np.arange(2); w = .36
    for j, (m, c) in enumerate((("SCEPTR", GRIS), ("SCEPTR + echelle locale", BLEU))):
        v = [float(t25[(t25.corpus == c2) & (t25.methode == m)].gain.iloc[0])
             for c2 in ("dextrameres ITRAP", "VDJdb")]
        ax[0, 2].bar(x + (j - .5) * w, v, w, color=c, linewidth=0)
    ax[0, 2].set_xticks(x); ax[0, 2].set_xticklabels(["dextramers", "VDJdb"])
    ax[0, 2].set_ylabel("macro gain at P@10"); ax[0, 2].set_ylim(0, 2.15)
    ax[0, 2].axhline(1, color="k", lw=.6, ls=":")
    ax[0, 2].annotate("chance", (1.36, 1.03))
    titre(ax[0, 2], "SCEPTR too")
    legende(leg[0], [("s", c, l) for l, _, c in voisines]
            + [("o", "k", "dextramers"), ("s", "k", "VDJdb")], titre="method")
    lettres(fig, ax)
    sauve(fig, "fig5_alternatives")


def figure6():
    """The correction as a post-processing step for three different base representations."""
    t = pd.read_csv(TABLES / "tour28_immrep_multi.csv")
    noms = [("TCRdist (cadre IMGT)", "TCRdist"), ("CDR3 Levenshtein a+b", "CDR3 Lev."),
            ("SCEPTR", "SCEPTR")]
    fig, ax, leg = grille(1, 2, 66, ratios=[1.6, 1.0])

    pente(ax[0, 0], [(lab, t[f"{c} brut"].values, t[f"{c} corrige"].values) for c, lab in noms])
    ax[0, 0].set_ylabel("micro-AUC per epitope")
    titre(ax[0, 0], "IMMREP22, inductive, 17 epitopes")

    d = [t[f"{c} corrige"].mean() - t[f"{c} brut"].mean() for c, _ in noms]
    y = np.arange(3)[::-1]
    ax[0, 1].barh(y, d, .55, color=BLEU, linewidth=0)
    for i, v in enumerate(d):
        ax[0, 1].annotate(f"{v:+.4f}", (v, y[i]), xytext=(4, -2), textcoords="offset points",
                          color=BLEU)
    ax[0, 1].set_yticks(y); ax[0, 1].set_yticklabels([lab for _, lab in noms])
    ax[0, 1].tick_params(axis="y", length=0); ax[0, 1].spines["left"].set_visible(False)
    ax[0, 1].set_xlim(0, max(d) * 1.75)
    ax[0, 1].axvline(0, color="k", lw=.6)
    ax[0, 1].set_xlabel("delta on mean micro-AUC")
    titre(ax[0, 1], "every base representation gains")
    legende(leg[0], [("-", BLEU, "epitope that gains"), ("-", VERMILLON, "epitope that loses"),
                     ("o", "k", "mean over epitopes")], titre="key")
    lettres(fig, ax)
    sauve(fig, "fig6_postprocessing")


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


def figure7():
    """How little the choice of reference set matters."""
    t = pd.read_csv(TABLES / "tour30_fonds_multiples.csv")
    t = t.assign(fam=t.fond.map(famille))
    ordre = ["full set", "random subsets", "one donor", "synthetic", "hostile controls"]
    fig, ax, leg = grille(1, 2, 62)
    for j, corp in enumerate(("dextrameres", "VDJdb")):
        u = t[t.corpus == corp]
        essaim(ax[0, j], [(f, [(r.delta, VERMILLON if f == "hostile controls" else BLEU)
                               for r in u[u.fam == f].itertuples()]) for f in ordre],
               xlabel="delta on macro gain at P@10")
        if j:
            ax[0, j].set_yticklabels([])
        titre(ax[0, j], "dextramers" if j == 0 else "VDJdb")
    legende(leg[0], [("o", BLEU, "genuine reference set"), ("o", VERMILLON, "hostile control"),
                     ("-", GRIS, "range of the family")], titre="twenty-six sets")
    lettres(fig, ax)
    sauve(fig, "fig7_fonds")


if __name__ == "__main__":
    figure1(); figure2(); figure3(); figure4(); figure5(); figure6(); figure7()
