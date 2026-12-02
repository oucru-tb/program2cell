"""Paper 1, Fig. 1: the problem, the method (PALM v5 with PALM-lite fractions) and the known-answer benchmark.
Schematic, drawn with matplotlib (vector PDF + PNG). Same palette as paper1_figures.py.
Usage: python paper1_fig1.py  -> docs/figures/paper1/fig1_method.{pdf,png}
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "docs", "figures", "paper1")
BLUE, ORANGE = "#2a78d6", "#eb6834"
BLUE_L, ORANGE_L = "#d6e6f8", "#fbdccf"
GREY, GREY_L, GREY_XL = "#8a8984", "#c9c8c3", "#f1f0ec"
INK, INK2 = "#0b0b0b", "#52514e"
CT = ["B", "Mono", "T", "NK"]
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "text.color": INK, "pdf.fonttype": 42,
                     "svg.fonttype": "none"})


def box(ax, x, y, w, h, title, body, fc=GREY_XL, ec=GREY_L, tc=INK):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.012", fc=fc, ec=ec, lw=0.8))
    ax.text(x + 0.012, y + h - 0.03, title, fontsize=7, fontweight="bold", color=tc, va="top")
    ax.text(x + 0.012, y + h - 0.085, body, fontsize=6, color=INK2, va="top", linespacing=1.35)


def arrow(ax, x0, y0, x1, y1, c=INK2):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", color=c, lw=0.8, shrinkA=0, shrinkB=0,
                                                        mutation_scale=7))


def bars(ax, x0, y0, vals, colors, w=0.022, scale=0.07, labels=True):
    """Small effect bar chart: one bar per cell type, baseline at y0."""
    ax.plot([x0 - 0.008, x0 + len(vals) * (w + 0.008)], [y0, y0], color=GREY, lw=0.6)
    for i, (v, c) in enumerate(zip(vals, colors)):
        x = x0 + i * (w + 0.008)
        ax.add_patch(Rectangle((x, y0), w, v * scale, fc=c, ec="none"))
        if labels:
            ax.text(x + w / 2, y0 - 0.035, CT[i], ha="center", va="top", fontsize=5.5, color=INK2)


def main():
    fig = plt.figure(figsize=(7.2, 5.0))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    # ---- a: the problem
    ax.text(0.01, 0.985, "a", fontsize=9, fontweight="bold", va="top")
    ax.text(0.04, 0.985, "Which cell types changed a pathway? The usual answer spreads one change over all types",
            fontsize=7.5, va="top")
    ax.text(0.06, 0.905, "Truth: only monocytes change", fontsize=6.5, color=INK2, va="top")
    bars(ax, 0.06, 0.80, [0, 1, 0, 0], [GREY_L, BLUE, GREY_L, GREY_L])
    ax.text(0.04, 0.955, "a bulk program change = more cells of a type (composition) + cells of a type changed (intrinsic)",
            fontsize=6, color=GREY, va="top")
    ax.text(0.40, 0.905, "Deconvolve → per-type score → t-test", fontsize=6.5, color=INK2, va="top")
    bars(ax, 0.42, 0.80, [0.45, 0.55, 0.4, 0.42], [ORANGE, BLUE, ORANGE, ORANGE])
    ax.text(0.42, 0.72, "change leaks into every type: 3 false calls", fontsize=6, color=ORANGE, va="top")
    ax.text(0.71, 0.905, "PALM (calibrated, 90% interval)", fontsize=6.5, color=INK2, va="top")
    vals = [0.05, 0.85, 0.08, 0.04]
    bars(ax, 0.73, 0.80, vals, [GREY_L, BLUE, GREY_L, GREY_L])
    for i, v in enumerate(vals):                       # intervals
        x = 0.73 + i * 0.030 + 0.011
        lo, hi = v - 0.22, v + 0.22
        ax.plot([x, x], [0.80 + lo * 0.07, 0.80 + hi * 0.07], color=INK, lw=0.7)
    ax.text(0.73, 0.72, "monocytes called; others: no call", fontsize=6, color=BLUE, va="top")
    arrow(ax, 0.35, 0.83, 0.39, 0.83, GREY); arrow(ax, 0.64, 0.83, 0.70, 0.83, GREY)

    # ---- b: the method
    ax.text(0.01, 0.675, "b", fontsize=9, fontweight="bold", va="top")
    ax.text(0.04, 0.675, "PALM v5: bulk counts + single-cell reference + gene programs → per-type effects with "
            "calibrated intervals", fontsize=7.5, va="top")
    w, h, y = 0.225, 0.195, 0.405
    xs = [0.02, 0.265, 0.51, 0.755]
    box(ax, xs[0], y, w, h, "1  Cell mix (PALM-lite)",
        "read fractions per sample from a\nmixture of reference profiles\n(multinomial EM, no MCMC)")
    box(ax, xs[1], y, w, h, "2  Reallocation",
        "split each gene's reads between\ncell types; program shift per type\nvs its reference profile\n"
        "(attenuated, leaks between types)")
    box(ax, xs[2], y, w, h, "3  Calibration",
        "reference donors not in the bulk,\nthinned into a synthetic bulk and a\nknown answer; maps estimates to\n"
        "the truth, with conformal error", fc=BLUE_L, ec=BLUE)
    box(ax, xs[3], y, w, h, "4  Effects and calls",
        "undo leakage across samples where\nthe design allows; interval widened\nby simulated cohorts of this study\n"
        "→ effect, 90% interval, call", fc=BLUE_L, ec=BLUE)
    for i in range(3):
        arrow(ax, xs[i] + w, y + h / 2, xs[i + 1], y + h / 2)

    # ---- c: the benchmark
    ax.text(0.01, 0.325, "c", fontsize=9, fontweight="bold", va="top")
    ax.text(0.04, 0.325, "Known-answer benchmark: 13 datasets, truth per cell type and program", fontsize=7.5, va="top")
    box(ax, 0.02, 0.03, 0.30, 0.25, "Donors split at random",
        "reference donors → profiles, calibration\ntest specimens (treated vs control) →\nstudy\n\n"
        "cell lines: MIX-Seq, Tahoe-100M\nblood: Kang IFN-β, Parse cytokines,\nZhang paclitaxel")
    box(ax, 0.35, 0.03, 0.30, 0.25, "Each test specimen thinned 50/50",
        "half 1, summed over cell types → bulk\n(real composition)\nhalf 2 → true per-type program shift\n\n"
        "truth β = treated − control, per\ncell type and program")
    box(ax, 0.68, 0.03, 0.30, 0.25, "Held-out protocol",
        "development: splits 0–29\nmethod frozen, decision rules written\nheld-out: splits 30–39, run once\n\n"
        "real bulk: COMBAT whole blood with\nsingle-cell truth from the same people", fc=BLUE_L, ec=BLUE)
    arrow(ax, 0.32, 0.155, 0.35, 0.155); arrow(ax, 0.65, 0.155, 0.68, 0.155)

    os.makedirs(OUT, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "fig1_method.%s" % ext), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
