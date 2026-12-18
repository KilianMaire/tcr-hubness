"""One style, one set of idioms, for every figure in this repository.

Both figure scripts import this module, so a size or a colour is defined once. Three conventions
are worth stating because the earlier figures broke all three.

Physical size. The canvas is a Nature double column, 183 mm, and the height is set explicitly.
Nothing ever passes bbox_inches="tight", which silently rescales the file and defeats the point of
fixing the size; constrained layout fits the content to the canvas instead of the reverse.

One text size. Every label, tick, title, legend entry and annotation is 7 pt in the same sans
family. Panel letters are the single exception, 8 pt bold, which is the usual convention. Nothing
uses mathtext: matplotlib renders a subscript at 0.7 of the surrounding size, so "N_10" written as
mathtext at 7 pt lands at 4.9 pt, under the 5 pt Nature minimum. Occurrence counts are therefore
written "N10" in plain text.

Legends live in their own column. An axes-anchored legend either sits on the data or spills onto
the neighbouring panel. Every figure here reserves a narrow column on the right of each row and
draws that row's legend into it, so a legend can never collide with anything.

The three plotting idioms below replace the three the earlier figures used.

  courbe_concentration  replaces a skewness bar or a before/after dumbbell. It shows what "a few
                        receptors take everything" actually means: the cumulative share of all
                        retrievals against the ranked receptors, with the diagonal as the
                        hub-free reference and the Gini coefficient as the one-number summary.
  demi_oeil             replaces a dot with an interval through it. It shows the bootstrap
                        distribution itself, so a reader sees how much of it sits on the wrong
                        side of zero rather than inferring it from two percentiles.
  essaim                replaces a stack of twenty-six interval rows. It groups the reference sets
                        by family and shows every one of them as a point.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ICI = Path(__file__).resolve().parent
TABLES = ICI.parent / "analysis" / "tables"
TIRAGES = ICI.parent / "analysis" / "draws"

MM = 1 / 25.4
LARGEUR = 183 * MM                       # Nature, double column
PT = 7                                   # every piece of text in the figure
PT_LETTRE = 8                            # except the panel letter

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": PT,
    "axes.titlesize": PT, "axes.labelsize": PT,
    "xtick.labelsize": PT, "ytick.labelsize": PT, "legend.fontsize": PT,
    "axes.linewidth": 0.6,
    "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.size": 2.6, "ytick.major.size": 2.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.0,
    "figure.dpi": 200, "savefig.dpi": 600,
    "svg.fonttype": "none",              # the font validator must be able to read the sizes
    "pdf.fonttype": 42,
})

# Wong (Nature Methods 2011) / Okabe-Ito, colourblind safe
BLEU, VERMILLON, VERT = "#0072B2", "#D55E00", "#009E73"
ORANGE, VIOLET = "#E69F00", "#CC79A7"
GRIS, GRIS_CLAIR = "#8C8C8C", "#DCDCDC"


# ------------------------------------------------------------------ canvas and furniture
def grille(nrow, ncol, hauteur_mm, ratios=None, largeur_legende=0.40):
    """A grid of panels plus one reserved legend column per row.

    Returns the figure, the (nrow, ncol) array of panels, and the list of legend axes. The legend
    axes are invisible; legende() draws into them.
    """
    w = list(ratios or [1.0] * ncol) + [largeur_legende]
    fig = plt.figure(figsize=(LARGEUR, hauteur_mm * MM), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.035, h_pad=0.030, wspace=0.045, hspace=0.055)
    gs = fig.add_gridspec(nrow, ncol + 1, width_ratios=w)
    ax = np.array([[fig.add_subplot(gs[r, c]) for c in range(ncol)] for r in range(nrow)])
    leg = []
    for r in range(nrow):
        a = fig.add_subplot(gs[r, ncol]); a.axis("off"); leg.append(a)
    return fig, ax, leg


def legende(ax, entrees, titre=None, y=0.5):
    """Draw a legend into a reserved column.

    entrees: (kind, colour, label) or (kind, colour, label, linestyle). "s" is a filled patch,
    "-" a line, anything else a marker.
    """
    h = []
    for e in entrees:
        kind, c, lab = e[0], e[1], e[2]
        ls = e[3] if len(e) > 3 else "-"
        if kind == "-":
            h.append(Line2D([], [], color=c, lw=1.4, ls=ls, label=lab))
        elif kind == "s":
            h.append(Patch(facecolor=c, edgecolor="none", label=lab))
        else:
            h.append(Line2D([], [], color=c, marker=kind, lw=0, ms=3.6, label=lab))
    l = ax.legend(handles=h, loc="center left", bbox_to_anchor=(-0.05, y), frameon=False,
                  handlelength=1.2, handletextpad=0.55, labelspacing=0.62, borderpad=0,
                  title=titre)
    if titre:
        l.get_title().set_fontsize(PT)
        l.get_title().set_ha("left")
    return l


def titre(ax, texte):
    ax.set_title(texte, loc="left", x=0.0, pad=4)


def lettres(fig, axes):
    """Panel letters, placed from the AXES BOX after layout.

    The tight bounding box is the wrong anchor: it swallows the y label and the tick labels, so
    on a panel with a long y label the letter drifts left into the neighbouring panel, and on the
    top row it lands off the canvas and is clipped. The axes box does not move: its top edge sits
    just under the title band, which is empty to the left of x0 because every title is set with
    loc="left", so a letter placed there can collide with nothing.
    """
    fig.canvas.draw()
    for a, t in zip(np.ravel(axes), "ABCDEFGHIJKLMNOP"):
        p = a.get_position()
        fig.text(max(p.x0 - 0.020, 0.001), min(p.y1 + 0.004, 0.994), t,
                 fontsize=PT_LETTRE, fontweight="bold", va="bottom", ha="left")


def sauve(fig, nom):
    for ext in ("svg", "pdf", "png"):
        fig.savefig(ICI / f"{nom}.{ext}")   # never bbox="tight": the size must stay exact
    plt.close(fig)
    print("wrote", nom)


# ------------------------------------------------------------------ idiom 1, concentration
def gini(n):
    s = np.sort(np.asarray(n, dtype=float))
    x = np.arange(1, len(s) + 1) / len(s)
    return float(1 - 2 * np.trapezoid(np.cumsum(s) / s.sum(), x))


def courbe_concentration(ax, series, xlabel="receptors, ranked by retrievals",
                         ylabel="cumulative share of all retrievals"):
    """Lorenz curve of the occurrence counts. series: (label, counts, colour)."""
    ax.plot([0, 1], [0, 1], color="k", lw=0.7, ls=":", zorder=1)
    out = []
    for lab, n, c in series:
        s = np.sort(np.asarray(n, dtype=float))
        x = np.arange(1, len(s) + 1) / len(s)
        ax.plot(x, np.cumsum(s) / s.sum(), color=c, lw=1.4, zorder=3)
        g = gini(n)
        out.append((lab, g))
        ax.annotate(f"Gini {g:.2f}", (0.62, np.interp(0.62, x, np.cumsum(s) / s.sum())),
                    xytext=(2, -8 if g > 0.3 else 4), textcoords="offset points", color=c)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_xticks([0, .5, 1]); ax.set_yticks([0, .5, 1])
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
    return out


# ------------------------------------------------------------------ idiom 2, half-eye
def demi_oeil(ax, lignes, ref=0.0, hauteur=0.80, xlabel=None, couleur_signe=True):
    """A ridge of half-eyes. lignes: (label, draws, colour); one row each, top to bottom.

    The density is the bootstrap distribution itself. When couleur_signe is on, the part of it on
    the wrong side of ref is filled in vermilion, which is the quantity a reader should weigh.
    """
    from scipy.stats import gaussian_kde
    y, etiquettes = [], []
    for i, (lab, d, c) in enumerate(lignes):
        b = -i
        d = np.asarray(d, dtype=float)
        xs = np.linspace(d.min(), d.max(), 400)
        k = gaussian_kde(d)(xs)
        k = k / k.max() * hauteur
        mauvais = VERMILLON if couleur_signe else c
        ax.fill_between(xs, b, b + k, where=xs > ref, color=c, alpha=.50, lw=0, zorder=2)
        ax.fill_between(xs, b, b + k, where=xs <= ref, color=mauvais, alpha=.50, lw=0, zorder=2)
        ax.plot(xs, b + k, color=c, lw=0.8, zorder=3)
        lo, hi = np.percentile(d, [2.5, 97.5])
        ax.plot([lo, hi], [b - .13] * 2, color="k", lw=1.2, solid_capstyle="butt", zorder=4)
        ax.plot(np.median(d), b - .13, "o", color="k", ms=2.6, zorder=5)
        y.append(b); etiquettes.append(lab)
    ax.axvline(ref, color="k", lw=0.7, zorder=1)
    ax.set_yticks(y); ax.set_yticklabels(etiquettes)
    ax.set_ylim(min(y) - .45, max(y) + hauteur + .18)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    if xlabel:
        ax.set_xlabel(xlabel)
    return y


# ------------------------------------------------------------------ idiom 3, swarm
def _decalage(v, largeur=0.30, pas=None):
    """Beeswarm offsets: bin the values, then spread the ties symmetrically inside the bin."""
    v = np.asarray(v, dtype=float)
    if len(v) < 2:
        return np.zeros(len(v))
    pas = pas or (np.ptp(v) / 24 or 1.0)
    b = np.round(v / pas).astype(int)
    off = np.zeros(len(v))
    for u in np.unique(b):
        i = np.where(b == u)[0]
        i = i[np.argsort(v[i])]
        off[i] = (np.arange(len(i)) - (len(i) - 1) / 2) * min(largeur, 0.9 / max(len(i), 1))
    return off


def essaim(ax, groupes, ref=0.0, xlabel=None, largeur=0.30):
    """One row per family, every member of the family as a point. groupes: (label, [(v, c)])."""
    y = []
    for i, (lab, points) in enumerate(groupes):
        b = -i
        v = np.array([p[0] for p in points])
        c = [p[1] for p in points]
        ax.scatter(v, b + _decalage(v, largeur), s=9, c=c, linewidths=0, zorder=3,
                   alpha=.9)
        if len(v) > 2:
            ax.plot([v.min(), v.max()], [b - .34] * 2, color=GRIS, lw=0.9,
                    solid_capstyle="butt", zorder=2)
        y.append(b)
    ax.axvline(ref, color="k", lw=0.7, zorder=1)
    ax.set_yticks(y); ax.set_yticklabels([g[0] for g in groupes])
    ax.set_ylim(min(y) - .6, max(y) + .6)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    if xlabel:
        ax.set_xlabel(xlabel)
    return y


def ticks_symlog(ax, valeurs, axe="x"):
    """Plain tick labels on a symlog axis.

    Matplotlib renders the exponent of a 10^n label at 0.7 of the tick size, which puts it at
    4.9 pt here, under the Nature minimum and unreadable in print. Every log or symlog axis in
    these figures therefore carries written-out numbers.
    """
    e = ax.xaxis if axe == "x" else ax.yaxis
    (ax.set_xticks if axe == "x" else ax.set_yticks)(
        valeurs, [("%g" % v) for v in valeurs])
    e.set_minor_locator(__import__("matplotlib").ticker.NullLocator())


def tirages(clef):
    return np.load(TIRAGES / f"{clef}.npy")
