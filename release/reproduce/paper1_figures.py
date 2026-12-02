"""Paper 1 figures from the held-out v5 results (2026-11-30). Static manuscript figures (vector PDF + PNG).

Fig. 2  a  false-call rate on unchanged pairs per pipeline (mean over 13 datasets; dots = datasets), PALM highlighted
        b  power on the known program at a matched false-call rate (0.022, PALM's own rate; oracle threshold per
           dataset for every pipeline, matched_fpr.py)
        c  PALM coverage of the 90% interval per dataset (nominal 0.90)
        d  COMBAT real whole blood (truth from the same people's single-cell data): calls per split, split into
           calls on unchanged pairs and other calls, platform-offset bulk (incl. InstaPrism / BayesPrism + t-test)
        e  COMBAT finding: per workflow x pair, share of subsets with a call (interferon in 7 types; CD14 mono
           NF-kB / TNFa), coloured false / right-sign / wrong-sign (combat_story.py)
ED 1    false-call rate per dataset x pipeline (heatmap, one sequential hue)
ED 2    PTB spike-in (run_ptb outputs)
ED 3    power: at each pipeline's own threshold (BH q < 0.1) and at matched false-call rates 0.05 and 0.10
ED 4    association section (held-out 50-59): false-call rate per arm, per split, 5 dataset rows
ED 5    BayesPrism vs InstaPrism (effect r per split; matched-rate power with PALM)
ED 6    informative non-calls per dataset (noncall_informative.py)
Sources: benchmarks/dev/practice (BH q < 0.1 rows), causal_loop v5 (PALM-lite fractions), combat_practice + combat_v5. Splits 30-39.
Colour: PALM = categorical slot 1 (blue), every other pipeline neutral grey and named on the axis (no per-pipeline
hue; 9 pipelines exceed the categorical cap). COMBAT stack: slot 2 (orange) = calls on unchanged pairs, grey = other.
Usage: python paper1_figures.py  -> docs/figures/paper1/
"""
import glob, json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.environ.get("PROGRAM2CELL_DATA", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # data, benchmarks/, results/
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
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


# freeze v5 with PALM-lite fractions on every dataset (causal_loop.py; "v5f" in the development repository)
PALM_EST = "v5"


def practice_table():
    import practice_vs_palm as pv
    os.environ["PALM_EST"] = PALM_EST
    pv.PALM_EST = PALM_EST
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
                                                                        "%s__s3?__%s.json" % (d, PALM_EST)))]
        out[d] = np.mean(v)
    return pd.Series(out)


def combat():
    import combat_practice as cp
    t = cp.summary(splits=list(range(30, 40)))
    t = t.reset_index()
    t = t[(t.bulk == "real_offset") & t.rule.isin(["palm", "bh10"])]
    return t


COMBAT_NAMES = {"palm_v5": "PALM (v5)", "toast": "TOAST", "tca": "TCA", "enigma": "ENIGMA", "bmind": "bMIND",
                "bayesprism": "BayesPrism + t-test", "instaprism": "InstaPrism + t-test"}
FINDING_COLS = [("B", "JAK-STAT"), ("CD14 Mono", "JAK-STAT"), ("CD16 Mono", "JAK-STAT"), ("CD4 T", "JAK-STAT"),
                ("CD8 T", "JAK-STAT"), ("DC", "JAK-STAT"), ("NK", "JAK-STAT"), ("CD14 Mono", "NFkB"),
                ("CD14 Mono", "TNFa")]


def combat_finding(ax):
    """Fig. 2e: per workflow (rows) and cell type x program (columns), the share of the 10 COMBAT subsets with a
    call (dot area). Orange = calls on a pair the single-cell truth says did not change (|beta| < 0.05); blue =
    right-sign calls on a true change; grey = wrong-sign calls. Platform-offset bulk (combat_story.py)."""
    d = pd.read_csv(os.path.join(ROOT, "benchmarks", "dev", "combat_story", "pairs.csv"))
    d = d[d.bulk == "real_offset"].set_index(["method", "cell_type", "program"])
    rows = [m for m in COMBAT_NAMES if m in d.index.get_level_values(0)]
    for i, m in enumerate(rows):
        y = len(rows) - 1 - i
        for j, (ct, pg) in enumerate(FINDING_COLS):
            r = d.loc[(m, ct, pg)]
            if r.call_rate == 0:
                ax.scatter(j, y, s=3, color=GREY_L, lw=0, zorder=2)
                continue
            if abs(r.beta) < 0.05:
                parts = [(r.call_rate, ORANGE)]
            else:
                parts = [(r.right_rate, BLUE), (r.call_rate - r.right_rate, GREY)]
            # one dot per colour, area = share of subsets; the larger part drawn first
            for share, c in sorted(parts, key=lambda p: -p[0]):
                if share > 0:
                    ax.scatter(j, y, s=150 * share, color=c, edgecolor="white", lw=0.8, zorder=3)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([COMBAT_NAMES[m] for m in rows][::-1])
    ax.get_yticklabels()[-1].set_fontweight("bold")
    truth = [d.loc[("palm_v5", ct, pg)].beta for ct, pg in FINDING_COLS]
    ax.set_xticks(range(len(FINDING_COLS)))
    ax.set_xticklabels(["%s\n%s\ntruth %+.2f" % (ct.replace(" Mono", " mono"), pg.replace("NFkB", "NF-κB")
                                                 .replace("TNFa", "TNFα"), b)
                        for (ct, pg), b in zip(FINDING_COLS, truth)], fontsize=6)
    ax.axvline(6.5, color=GRID, lw=0.8)
    ax.set_xlim(-0.6, len(FINDING_COLS) - 0.4)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.tick_params(length=0)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.text(3, len(rows) - 0.05, "interferon (JAK-STAT): no change in any type", ha="center", va="bottom",
            fontsize=6.5, color=INK2)
    ax.text(7.5, len(rows) - 0.05, "true monocyte changes", ha="center", va="bottom", fontsize=6.5, color=INK2)
    from matplotlib.lines import Line2D
    h = [Line2D([], [], ls="", marker="o", ms=6, color=c, mec="white", label=l)
         for c, l in ((ORANGE, "call on an unchanged pair"), (BLUE, "right-sign call on a true change"),
                      (GREY, "wrong-sign call"))]
    h.append(Line2D([], [], ls="", marker="o", ms=np.sqrt(150 * 1.0) / 1.25, color=INK2, mec="white",
                    label="area = share of 10 subsets"))
    ax.legend(handles=h, frameon=False, fontsize=6, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.set_title("e", loc="left", fontweight="bold", fontsize=9, x=-0.24)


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


def matched(alpha):
    d = pd.read_csv(os.path.join(ROOT, "benchmarks", "dev", "matched_fpr", "matched_fpr_rows.csv"))
    d = d[np.isclose(d.alpha, alpha)]
    return d.groupby(["method", "dataset"])[["fpr_null", "tpr_t"]].mean().reset_index()


def fig2():
    t = practice_table()
    order = [p for p in PIPE if p[0] in set(t.method)]
    fig = plt.figure(figsize=(7.2, 7.9))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.15, 1, 0.95], hspace=0.62, wspace=1.0)
    ax = fig.add_subplot(gs[0, 0])
    dotpanel(ax, t, "fpr_null", order, "False-call rate on unchanged pairs", ref=0.10)
    ax.set_title("a", loc="left", fontweight="bold", fontsize=9)
    ax = fig.add_subplot(gs[0, 1])
    m = matched(0.022)
    dotpanel(ax, m.dropna(subset=["tpr_t"]), "tpr_t", order, "Power at a matched false-call rate (0.022)")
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
    names = COMBAT_NAMES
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
    combat_finding(fig.add_subplot(gs[2, :]))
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


def ed3(t):
    order = [p for p in PIPE if p[0] in set(t.method)]
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(wspace=1.1))
    panels = [(t.dropna(subset=["tpr_t"]), "Power, own threshold (BH q < 0.1)"),
              (matched(0.05).dropna(subset=["tpr_t"]), "Power, matched false-call rate 0.05"),
              (matched(0.10).dropna(subset=["tpr_t"]), "Power, matched false-call rate 0.10")]
    for ax, (d, lab), k in zip(axs, panels, "abc"):
        dotpanel(ax, d, "tpr_t", order, lab)
        ax.set_title(k, loc="left", fontweight="bold", fontsize=9)
        if k != "a":
            ax.set_yticklabels([])
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "ed3_power.%s" % ext), dpi=300, bbox_inches="tight")
    plt.close(fig)


def ed4():
    import association_compare as ac
    rows = ac.ROWS
    title = {("mcf_grad_ida", "assembled"): "McFarland idasanutlin\ngradient",
             ("mcf_grad_tram", "assembled"): "McFarland trametinib\ngradient",
             ("combat_covid", "real"): "COMBAT COVID\nreal bulk",
             ("combat_covid", "real_self"): "COMBAT, own-cohort\nreference (further)",
             ("combat_covid", "sc"): "COMBAT, sc pseudo-bulk\n(further)"}
    arms = [("u", "PALM unmixing"), ("i", "InstaPrism + correlation"), ("l", "GSVA + Spearman")]
    fig, axs = plt.subplots(1, len(rows), figsize=(7.2, 1.9), sharey=True, gridspec_kw=dict(wspace=0.25))
    for ax, key in zip(axs, rows):
        sp = [x for x in (ac.load(*key, s) for s in range(50, 60)) if x is not None]
        for i, (a, name) in enumerate(arms):
            v = [ac.metrics([x], a)["fpr"] for x in sp if a + "_calls" in x]
            y = len(arms) - 1 - i
            c = BLUE if a == "u" else GREY
            jit = (np.random.default_rng(i).random(len(v)) - 0.5) * 0.35
            ax.scatter(v, y + jit, s=6, color=BLUE if a == "u" else GREY_L, lw=0, zorder=2)
            mu = ac.metrics([x for x in sp if a + "_calls" in x], a)["fpr"]
            ax.plot([mu, mu], [y - 0.32, y + 0.32], color=c, lw=2.2, solid_capstyle="round", zorder=3)
        ax.axvline(0.10, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
        ax.set_xlim(-0.03, 1.03)
        ax.set_title(title[key], fontsize=6.5)
        ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
        ax.tick_params(axis="y", length=0)
    axs[0].set_yticks(range(len(arms)))
    axs[0].set_yticklabels([n for _, n in arms][::-1])
    axs[0].get_yticklabels()[-1].set_fontweight("bold")
    fig.supxlabel("False-call rate on unchanged pairs (held-out splits 50-59)", fontsize=7, y=-0.08)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "ed4_association.%s" % ext), dpi=300, bbox_inches="tight")
    plt.close(fig)


BP_DS = ["kang", "mcf_ida", "mcf_tram", "tahoe_tram", "zhang"]


def ed5():
    """BayesPrism vs InstaPrism (same inputs, 50 held-out splits): a effect Pearson with the truth per split;
    b power on the known program at the matched false-call rate 0.022 per dataset (with PALM)."""
    r = []
    for ds in BP_DS:
        for s in range(30, 40):
            for m in ("bayesprism", "instaprism"):
                for x in json.load(open(os.path.join(ROOT, "benchmarks", "dev", ds, "s%d__%s.json" % (s, m)))):
                    if x.get("row") == "model":
                        r.append(dict(ds=ds, s=s, m=m, r=x["eff_pearson"]))
    p = pd.DataFrame(r).pivot_table(index=["ds", "s"], columns="m", values="r")
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw=dict(wspace=0.9, width_ratios=[1, 1.25]))
    ax = axs[0]
    ax.plot([0.4, 1], [0.4, 1], color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.scatter(p.instaprism, p.bayesprism, s=10, color=GREY, lw=0.4, edgecolor="white", zorder=2)
    ax.set_xlabel("InstaPrism: effect r with the truth")
    ax.set_ylabel("BayesPrism: effect r with the truth")
    ax.set_xlim(0.4, 1.0); ax.set_ylim(0.4, 1.0); ax.set_aspect("equal")
    ax.grid(color=GRID, lw=0.5, zorder=0)
    ax.set_title("a", loc="left", fontweight="bold", fontsize=9)
    ax = axs[1]
    m = matched(0.022)
    m = m[m.dataset.isin(BP_DS) & m.method.isin(["palm", "bayesprism", "instaprism"])].dropna(subset=["tpr_t"])
    dss = [d for d in BP_DS if d in set(m.dataset)]
    lab = [("palm", "PALM (v5)", BLUE, 0.22), ("bayesprism", "BayesPrism + score", GREY, 0.0),
           ("instaprism", "InstaPrism + score", GREY_L, -0.22)]
    for meth, name, c, off in lab:
        v = m[m.method == meth].set_index("dataset").reindex(dss).tpr_t
        ax.barh(np.arange(len(dss))[::-1] + off, v.values, height=0.2, color=c, edgecolor="white", lw=0.6, label=name)
    ax.set_yticks(np.arange(len(dss))[::-1])
    ax.set_yticklabels([DSNAME[d] for d in dss])
    ax.set_xlim(0, 1.0)
    ax.set_xlabel("Power at a matched false-call rate (0.022)")
    ax.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    ax.tick_params(axis="y", length=0)
    ax.legend(frameon=False, fontsize=6, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.set_title("b", loc="left", fontweight="bold", fontsize=9)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "ed5_bayesprism.%s" % ext), dpi=300, bbox_inches="tight")
    plt.close(fig)


def ed6():
    """Informative non-calls (noncall_informative.py, margin 0.2): per dataset, share of PALM's non-calls whose
    interval rules out a change >= 0.2 vs undetermined."""
    d = pd.read_csv(os.path.join(ROOT, "benchmarks", "dev", "noncall", "rows.csv"))
    d = d[np.isclose(d.margin, 0.2)].groupby("dataset").mean(numeric_only=True).reindex(DS)
    fig, ax = plt.subplots(figsize=(4.2, 2.9))
    y = np.arange(len(DS))[::-1]
    ax.barh(y, d.ruled_out_share, height=0.6, color=BLUE, edgecolor="white", lw=0.8, label="rules out a change ≥ 0.2")
    ax.barh(y, 1 - d.ruled_out_share, left=d.ruled_out_share, height=0.6, color=GREY_L, edgecolor="white", lw=0.8,
            label="undetermined")
    for yi, w, wr in zip(y, d.ruled_out_share, d.ruled_out_wrong):
        ax.text(1.02, yi, "%.1f%%" % (100 * wr), va="center", fontsize=6, color=INK2)
    ax.text(1.02, len(DS) - 0.2, "wrong", fontsize=6, color=INK2, va="bottom")
    ax.set_yticks(y)
    ax.set_yticklabels([DSNAME[x] for x in DS], fontsize=6)
    ax.axhline(len(PBMC) - 0.5, color="white", lw=2)
    ax.set_xlim(0, 1)
    ax.set_xlabel("Share of PALM's non-calls (held-out splits 30-39)")
    ax.tick_params(axis="y", length=0)
    ax.legend(frameon=False, fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "ed6_noncalls.%s" % ext), dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    t = fig2()
    ed1(t)
    ed2()
    ed3(t)
    ed4()
    ed5()
    ed6()
    print("written to", OUT)
