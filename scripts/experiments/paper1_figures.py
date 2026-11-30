"""Paper 1 figures from the held-out v5 results (2026-11-30). Static manuscript figures (vector PDF + PNG).

Fig. 2  a  false-call rate on unchanged pairs per pipeline (mean over 13 datasets; dots = datasets), PALM highlighted
        b  power on the known program per pipeline (same order)
        c  PALM coverage of the 90% interval per dataset (nominal 0.90)
        d  COMBAT real whole blood (truth from the same people's single-cell data): calls per split, split into
           calls on unchanged pairs and other calls, platform-offset bulk
ED 1    false-call rate per dataset x pipeline (heatmap, one sequential hue)
Sources: benchmarks/dev/practice (BH q < 0.1 rows), causal_loop v5, combat_practice + combat_v5. Splits 30-39.
Colour: PALM = categorical slot 1 (blue), every other pipeline neutral grey and named on the axis (no per-pipeline
hue; 9 pipelines exceed the categorical cap). COMBAT stack: slot 2 (orange) = calls on unchanged pairs, grey = other.
Usage: python paper1_figures.py  -> docs/figures/paper1/
"""
import glob, json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = "C:/Users/duy.pham/Documents/dev/program2cell"
sys.path.insert(0, os.path.join(ROOT, "scripts", "experiments"))
OUT = os.path.join(ROOT, "docs", "figures", "paper1")
BLUE, ORANGE = "#2a78d6", "#eb6834"
GREY, GREY_L = "#8a8984", "#c9c8c3"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
CELL = ["mcf_ida", "mcf_tram", "tahoe_enc", "tahoe_gem", "tahoe_rmc", "tahoe_tram"]
PBMC = ["kang", "zhang", "parse_gmcsf", "parse_ifnb", "parse_ifng", "parse_il4", "parse_tnf"]
DS = CELL + PBMC
DSNAME = {"mcf_ida": "McFarland idasanutlin", "mcf_tram": "McFarland trametinib", "tahoe_enc": "Tahoe encorafenib",
          "tahoe_gem": "Tahoe gemcitabine", "tahoe_rmc": "Tahoe RMC-6236", "tahoe_tram": "Tahoe trametinib",
          "kang": "Kang IFN-β", "zhang": "Zhang paclitaxel", "parse_gmcsf": "Parse GM-CSF", "parse_ifnb": "Parse IFN-β",
          "parse_ifng": "Parse IFN-γ", "parse_il4": "Parse IL-4", "parse_tnf": "Parse TNF"}
PIPE = [("palm", "PALM (v5)"), ("toast", "TOAST"), ("tca", "TCA"), ("bmind", "bMIND"), ("reallocation", "NNLS + score"),
        ("cibersort", "CIBERSORT + score"), ("instaprism", "InstaPrism + score"), ("enigma", "ENIGMA"),
        ("naive", "Bulk score")]

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.6, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "text.color": INK, "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})


def practice_table():
    import practice_vs_palm as pv
    os.environ["PALM_EST"] = "v5"
    pv.PALM_EST = "v5"
    rows = [r for f in sorted(glob.glob(os.path.join(pv.OUT, "*.json"))) if f.endswith("__practice.json")
            for r in json.load(open(f))] + pv._palm_rows()
    df = pd.DataFrame(rows)
    df = df[df.split.between(30, 39) & df.dataset.isin(DS)]
    df = df[(df.kind == "palm") | ((df.kind == "practice") & (df.rule == "bh10"))]
    return df.groupby(["method", "dataset"])[["fpr_null", "tpr_t", "cov"]].mean().reset_index()


def coverage():
    out = {}
    for d in DS:
        v = [json.load(open(f))["cov"] for f in glob.glob(os.path.join(ROOT, "benchmarks", "dev", "causal_loop",
                                                                        "%s__s3?__v5.json" % d))]
        out[d] = np.mean(v)
    return pd.Series(out)


def combat():
    import combat_practice as cp
    t = cp.summary(splits=list(range(30, 40)))
    t = t.reset_index()
    t = t[(t.bulk == "real_offset") & t.rule.isin(["palm", "bh10"])]
    return t


def dotpanel(ax, t, col, order, xlabel, ref=None):
    for i, (m, name) in enumerate(order):
        g = t[t.method == m]
        if g.empty:
            continue
        c = BLUE if m == "palm" else GREY
        y = len(order) - 1 - i
        jit = (np.random.default_rng(i).random(len(g)) - 0.5) * 0.35
        ax.scatter(g[col], y + jit, s=7, color=c if m == "palm" else GREY_L, lw=0, zorder=2, alpha=0.9)
        mu = g[col].mean()
        ax.plot([mu, mu], [y - 0.32, y + 0.32], color=c, lw=2.2, solid_capstyle="round", zorder=3)
        ax.text(1.06, y, "%.2f" % mu, ha="left", va="center", fontsize=6.5, color=INK if m == "palm" else INK2,
                fontweight="bold" if m == "palm" else "normal", transform=ax.get_yaxis_transform())
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([n for _, n in order][::-1])
    for lab in ax.get_yticklabels():
        if lab.get_text().startswith("PALM"):
            lab.set_fontweight("bold")
    ax.set_xlabel(xlabel)
    ax.set_xlim(-0.03, 1.03)
    ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    ax.tick_params(axis="y", length=0)
    ax.text(1.06, len(order) - 0.35, "mean", ha="left", va="bottom", fontsize=6, color=INK2,
            transform=ax.get_yaxis_transform())
    if ref is not None:
        ax.axvline(ref, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)


def fig2():
    t = practice_table()
    order = [p for p in PIPE if p[0] in set(t.method)]
    fig = plt.figure(figsize=(7.2, 5.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.45, wspace=1.0)
    ax = fig.add_subplot(gs[0, 0])
    dotpanel(ax, t, "fpr_null", order, "False-call rate on unchanged pairs", ref=0.10)
    ax.set_title("a", loc="left", fontweight="bold", fontsize=9)
    ax = fig.add_subplot(gs[0, 1])
    dotpanel(ax, t.dropna(subset=["tpr_t"]), "tpr_t", order, "Power on the known program")
    ax.set_title("b", loc="left", fontweight="bold", fontsize=9)
    # c coverage per dataset
    ax = fig.add_subplot(gs[1, 0])
    cv = coverage().reindex(DS)
    y = np.arange(len(DS))[::-1]
    ax.axvline(0.90, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.scatter(cv.values, y, s=16, color=BLUE, lw=0.6, edgecolor="white", zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([DSNAME[d] for d in DS], fontsize=6)
    ax.set_xlim(0.80, 1.01)
    ax.set_xlabel("PALM coverage of the 90% interval")
    ax.text(0.902, len(DS) - 0.3, "nominal 0.90", fontsize=6, color=INK2, va="bottom")
    ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    ax.tick_params(axis="y", length=0)
    ax.axhline(len(PBMC) - 0.5, color=GRID, lw=0.6)
    ax.text(0.805, len(DS) - 1.0, "cell lines", ha="left", va="center", fontsize=6, color=INK2)
    ax.text(0.805, len(PBMC) - 1.0, "blood cells", ha="left", va="center", fontsize=6, color=INK2)
    ax.set_title("c", loc="left", fontweight="bold", fontsize=9)
    # d COMBAT stacked calls
    ax = fig.add_subplot(gs[1, 1])
    cb = combat()
    names = {"palm_v5": "PALM (v5)", "toast": "TOAST", "tca": "TCA", "bmind": "bMIND", "enigma": "ENIGMA"}
    cb = cb[cb.method.isin(names)].set_index("method").reindex([m for m in names if m in set(cb.method)])
    yy = np.arange(len(cb))[::-1]
    null, other = cb["null_calls"].values, (cb["calls"] - cb["null_calls"]).values
    ax.barh(yy, null, height=0.55, color=ORANGE, edgecolor="white", lw=1, label="on unchanged pairs", zorder=2)
    ax.barh(yy, other, left=null, height=0.55, color=GREY_L, edgecolor="white", lw=1, label="other calls", zorder=2)
    for yi, n, o in zip(yy, null, other):
        ax.text(n + o + 0.4, yi, "%.1f" % (n + o), va="center", fontsize=6, color=INK2)
    ax.set_yticks(yy)
    ax.set_yticklabels([names[m] for m in cb.index])
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.set_xlabel("Calls per study (of 49 cell type × program pairs)")
    ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    ax.tick_params(axis="y", length=0)
    ax.legend(frameon=False, fontsize=6, loc="upper right")
    ax.set_title("d", loc="left", fontweight="bold", fontsize=9)
    ax.text(0, -0.30, "COMBAT whole blood, truth from the same people's single-cell data", transform=ax.transAxes,
            fontsize=6, color=INK2)
    os.makedirs(OUT, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "fig2_heldout.%s" % ext), dpi=300, bbox_inches="tight")
    plt.close(fig)
    return t


def ed1(t):
    order = [p for p in PIPE if p[0] in set(t.method)]
    M = t.pivot(index="dataset", columns="method", values="fpr_null").reindex(index=DS, columns=[m for m, _ in order])
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("blue_seq", ["#f4f8fd", "#a9c8ef", "#2a78d6", "#0d3b73"])
    im = ax.imshow(M.values, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            if np.isfinite(v):
                ax.text(j, i, "%.2f" % v, ha="center", va="center", fontsize=5.5, color="white" if v > 0.45 else INK)
    ax.set_xticks(range(M.shape[1]))
    ax.set_xticklabels([n for _, n in order], rotation=40, ha="right")
    ax.set_yticks(range(M.shape[0]))
    ax.set_yticklabels([DSNAME[d] for d in DS])
    ax.axhline(len(CELL) - 0.5, color="white", lw=2)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label("False-call rate on unchanged pairs")
    cb.outline.set_visible(False)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "ed1_false_calls_per_dataset.%s" % ext), dpi=300, bbox_inches="tight")
    plt.close(fig)


def ed2():
    """PTB MDR vs DS spike-in (ptb_spike.py SINGLE): IFN-gamma +0.3 planted in one cell type at a time into the real
    MDR samples; estimate and 90% interval per planted type (freeze v5)."""
    d = os.path.join(ROOT, "results", "ptb", "spike")
    order = ["Neutro", "CD14 Mono", "DC", "CD16 Mono", "CD4 T", "NK", "CD8 T", "B"]
    rows = []
    for ct in order:
        f = os.path.join(d, "single_%s_IFNg_0.3.csv" % ct.replace(" ", ""))
        if os.path.exists(f):
            t = pd.read_csv(f)
            rows.append(t[(t.cell_type == ct) & (t.program == "IFNg")].iloc[0])
    if not rows:
        return
    fig, ax = plt.subplots(figsize=(3.6, 2.6))
    y = np.arange(len(rows))[::-1]
    ax.axvline(0, color=INK2, lw=0.6)
    ax.axvline(0.3, color=ORANGE, lw=0.8, ls=(0, (3, 2)))
    ax.text(0.3, len(rows) - 0.4, "planted +0.3", color=INK2, fontsize=6, ha="center", va="bottom")
    for yi, r in zip(y, rows):
        c = BLUE if r.called else GREY
        ax.plot([r.lo, r.hi], [yi, yi], color=c, lw=1.6, solid_capstyle="round", zorder=2)
        ax.scatter([r.effect], [yi], s=18, color=c, edgecolor="white", lw=0.6, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([r.cell_type for r in rows])
    ax.set_xlabel("Estimated IFN-γ change (90% interval)")
    ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    ax.tick_params(axis="y", length=0)
    from matplotlib.lines import Line2D
    ax.legend([Line2D([], [], color=BLUE, lw=1.6, marker="o", ms=4), Line2D([], [], color=GREY, lw=1.6, marker="o", ms=4)],
              ["called", "not called"], frameon=False, fontsize=6, loc="lower right")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "ed2_ptb_spike_in.%s" % ext), dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    t = fig2()
    ed1(t)
    ed2()
    print("written to", OUT)
