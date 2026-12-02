"""LaTeX Supplementary Tables from the locked result files (docs/tables/paper1, benchmarks/dev).
Usage: python paper/make_tables.py  -> paper/tables/*.tex"""
import os, re
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(ROOT, "docs", "tables", "paper1")
OUT = os.path.join(ROOT, "paper", "tables")
NAME = {"palm": "PALM v5", "toast": "TOAST + ULM", "tca": "TCA + ULM", "bmind": "bMIND + ULM",
        "enigma": "ENIGMA + ULM", "reallocation": "NNLS + score", "cibersort": "CIBERSORT + score",
        "instaprism": "InstaPrism + score", "bayesprism": "BayesPrism + score$^{a}$", "naive": "Bulk score"}


def f(x, d=3):
    return "--" if pd.isna(x) else ("%.*f" % (d, x))


def esc(s):
    return s.replace("&", "\\&").replace("%", "\\%").replace("_", "\\_").replace("β", "$\\beta$") \
        .replace("γ", "$\\gamma$").replace("−", "$-$")


def write(name, body):
    os.makedirs(OUT, exist_ok=True)
    open(os.path.join(OUT, name), "w", encoding="utf-8").write(body)


def st1():
    t = pd.read_csv(os.path.join(T, "ST1_heldout_per_dataset.csv"), index_col=0)
    cols = ["PALM cov", "PALM fpr_null", "PALM tpr_t", "PALM auroc", "PALM r", "PALM (v5) power @0.022",
            "InstaPrism + score false-call rate", "CIBERSORT + score false-call rate", "TOAST false-call rate",
            "bMIND false-call rate", "InstaPrism + score power @0.022", "CIBERSORT + score power @0.022"]
    head = ["Coverage", "False calls", "Power", "AUROC", "$r$", "Power$_{0.022}$",
            "InstaPrism", "CIBERSORT", "TOAST", "bMIND", "InstaPrism", "CIBERSORT"]
    rows = []
    for ds, r in t.iterrows():
        rows.append(("\\midrule\n" if ds == "Mean" else "") + esc(ds) + " & " + " & ".join(
            f(r[c], 2) for c in cols) + " \\\\")
    body = ("\\begin{tabular}{l" + "r" * len(cols) + "}\n\\toprule\n"
            " & \\multicolumn{6}{c}{PALM v5 (PALM-lite fractions)} & \\multicolumn{4}{c}{False calls, BH $q<0.1$} & "
            "\\multicolumn{2}{c}{Power$_{0.022}$} \\\\\n\\cmidrule(lr){2-7}\\cmidrule(lr){8-11}\\cmidrule(lr){12-13}\n"
            "Dataset & " + " & ".join(head) + " \\\\\n\\midrule\n" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
    write("st1.tex", body)


def st1b():
    t = pd.read_csv(os.path.join(T, "ST1b_pipelines_summary.csv"))
    rows = []
    for kind, lab in (("palm", None), ("practice", "Current practice (called at BH $q<0.1$)"),
                      ("palm_module", "PALM module on each pipeline's fractions")):
        d = t[t.kind == kind]
        if lab:
            rows.append("\\midrule\n\\multicolumn{8}{l}{\\textit{%s}} \\\\" % lab)
        for _, r in d.iterrows():
            nm = NAME.get(r.method, r.method)
            if kind == "palm_module":
                nm = nm.replace(" + score", "").replace(" + ULM", "").replace("$^{a}$", "") + \
                    (" fractions" if r.method not in ("toast", "tca", "bmind", "enigma") else " (NNLS fractions)")
                if r.method in ("toast", "tca", "bmind", "enigma"):
                    continue
            rows.append("%s & %s & %s & %s & %s & %s & %s & %d \\\\" % (
                nm, f(r["cov"], 2), f(r.fpr_null), f(r.tpr_t, 2), f(r.auroc), f(r.fpr_blood), f(r.fpr_cell_lines),
                r.n_datasets))
    body = ("\\begin{tabular}{lrrrrrrr}\n\\toprule\nPipeline & Coverage & False calls & Power & AUROC & "
            "False calls, blood & False calls, cell lines & Datasets \\\\\n\\midrule\n" + "\n".join(rows) +
            "\n\\bottomrule\n\\end{tabular}\n")
    write("st1b.tex", body)


DSN = {"mcf_ida": "McFarland idasanutlin", "mcf_tram": "McFarland trametinib", "tahoe_enc": "Tahoe encorafenib",
       "tahoe_gem": "Tahoe gemcitabine", "tahoe_rmc": "Tahoe RMC-6236", "tahoe_tram": "Tahoe trametinib",
       "kang": r"Kang IFN-$\beta$", "zhang": "Zhang paclitaxel", "parse_gmcsf": "Parse GM-CSF",
       "parse_ifnb": r"Parse IFN-$\beta$", "parse_ifng": r"Parse IFN-$\gamma$", "parse_il4": "Parse IL-4",
       "parse_tnf": r"Parse TNF-$\alpha$"}


def st3():
    t = pd.read_csv(os.path.join(T, "ST3_fraction_accuracy.csv"), index_col=0)
    m = ["PALM-lite", "InstaPrism", "BayesPrism", "CIBERSORT", "NNLS"]
    rows = []
    for ds, r in t.iterrows():
        rmse = [r["%s RMSE" % k] for k in m]
        best = np.nanargmin([rmse[0], rmse[1], np.inf, rmse[3], rmse[4]])
        cells = ["\\textbf{%s}" % f(v) if i == best else f(v) for i, v in enumerate(rmse)]
        cells += [f(r["%s per-type r" % k], 2) for k in m]
        rows.append(("\\midrule\n" if ds.startswith("Mean") else "") + (DSN.get(ds) or esc(ds)) + " & " +
                    " & ".join(cells) + " \\\\")
    body = ("\\begin{tabular}{l" + "r" * 10 + "}\n\\toprule\n & \\multicolumn{5}{c}{RMSE} & "
            "\\multicolumn{5}{c}{Per-type Pearson $r$} \\\\\n\\cmidrule(lr){2-6}\\cmidrule(lr){7-11}\n"
            "Dataset & " + " & ".join(m + m) + " \\\\\n\\midrule\n" + "\n".join(rows) +
            "\n\\bottomrule\n\\end{tabular}\n")
    write("st3.tex", body)


def st4():
    t = pd.read_csv(os.path.join(T, "ST4_runtime.csv"), index_col=0)
    cols = list(t.columns)
    short = {"PALM v5f (PALM-lite, whole pipeline)": "PALM v5", "PALM diff (fast)": "PALM \\texttt{diff}",
             "PALM joint NB fit (optional; fractions only)": "Joint NB fit$^{b}$"}
    body = ("\\begin{tabular}{r" + "r" * len(cols) + "}\n\\toprule\n$N$ & " +
            " & ".join(short.get(c, c) for c in cols) + " \\\\\n\\midrule\n" +
            "\n".join("%d & " % n + " & ".join("%.0f" % v for v in r.values) + " \\\\" for n, r in t.iterrows()) +
            "\n\\bottomrule\n\\end{tabular}\n")
    write("st4.tex", body)


def st5():
    t = pd.read_csv(os.path.join(T, "ST5_joint_vs_v5f.csv"))
    dn = {"kang": "Kang IFN-$\\beta$", "mcf_ida": "McFarland idasanutlin", "mcf_tram": "McFarland trametinib",
          "zhang": "Zhang paclitaxel"}
    rows = ["%s & %s & %s & %s & %s & %s & %s \\\\" % (dn[r.dataset] if r.fractions == "joint" else "",
                                                      "joint NB" if r.fractions == "joint" else "PALM-lite",
                                                      f(r["cov"]), f(r.fpr_null), f(r.tpr_t), f(r.auroc), f(r.r))
            for _, r in t.iterrows()]
    txt = open(os.path.join(T, "ST5_joint_vs_v5f.txt"), encoding="utf-8").read()
    diffs = re.findall(r"^\s+(\w+)\s+([+\-]\S+ \[.*?\] \(n = \d+\))", txt, flags=re.M)
    lab = {"cov": "Coverage", "fpr_null": "False calls", "tpr_t": "Power", "auroc": "AUROC", "r": "$r$"}
    d = "; ".join("%s %s" % (lab[k], re.sub(r"-(?=\d)", "$-$", v)) for k, v in diffs)
    body = ("\\begin{tabular}{llrrrrr}\n\\toprule\nDataset & Fractions & Coverage & False calls & Power & AUROC & $r$ "
            "\\\\\n\\midrule\n" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
    write("st5.tex", body)
    write("st5_note.tex", "PALM-lite minus joint, paired over dataset $\\times$ split [95\\% bootstrap CI]: " + d + ".\n")


if __name__ == "__main__":
    st1(); st1b(); st3(); st4(); st5()
    print("tables written to", OUT)
