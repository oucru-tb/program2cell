"""Paper 1 supplementary tables from stored held-out results (no refits) -> docs/tables/paper1/.

ST1  per dataset (held-out 30-39): PALM v5 coverage, false-call rate, power, responder AUROC, r with the truth;
     false-call rate and power (BH q < 0.1) of every other pipeline; power at matched false-call rate 0.022.
ST2  association section (held-out 50-59): per-arm metrics (copied from association_compare output).
ST3  fraction accuracy (fraction_accuracy.py summary); ST4 run time (runtime_scaling.py); ST5 joint vs PALM-lite
     fractions (needs the frozen joint rows from the development repository).
Usage: python paper1_tables.py
"""
import os, sys, shutil
import numpy as np, pandas as pd
ROOT = os.environ.get("PROGRAM2CELL_DATA", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # data, benchmarks/, results/
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper1_figures as pf

OUT = os.path.join(ROOT, "docs", "tables", "paper1")


def st1():
    t = pf.practice_table()
    import practice_vs_palm as pv
    palm = pd.DataFrame(pv._palm_rows())
    palm = palm[palm.split.between(30, 39) & palm.dataset.isin(pf.DS)]
    p = palm.groupby("dataset")[["cov", "fpr_null", "tpr_t", "auroc", "r"]].mean().add_prefix("PALM ")
    name = dict(pf.PIPE)
    f = t.pivot(index="dataset", columns="method", values="fpr_null")
    f = f[[m for m, _ in pf.PIPE if m in f and m != "palm"]].rename(columns=lambda m: name[m] + " false-call rate")
    w = t.pivot(index="dataset", columns="method", values="tpr_t")
    w = w[[m for m, _ in pf.PIPE if m in w and m != "palm"]].rename(columns=lambda m: name[m] + " power")
    m = pf.matched(0.022).pivot(index="dataset", columns="method", values="tpr_t")
    m = m[[k for k, _ in pf.PIPE if k in m]].rename(columns=lambda k: name[k] + " power @0.022")
    out = p.join(f).join(w).join(m).reindex(pf.DS)
    out.index = [pf.DSNAME[d] for d in out.index]
    out.loc["Mean"] = out.mean()
    return out.round(3)


def st1b():
    """Per pipeline, held-out 30-39 (dataset means, then mean over 13 datasets): coverage, false calls, power,
    responder AUROC for PALM, current practice (BH q < 0.1) and the PALM module on each pipeline's fractions;
    false calls in blood vs cell lines; PALM minus each cell-type-specific DE tool in power (paired, 95% CI)."""
    import glob as g, json
    import practice_vs_palm as pv
    from program2cell.compare import known_answer as ka
    os.environ["PALM_EST"] = pf.PALM_EST
    pv.PALM_EST = pf.PALM_EST
    rows = [r for f in sorted(g.glob(os.path.join(pv.OUT, "*.json"))) if f.endswith(("__practice.json", "__palm_module.json"))
            for r in json.load(open(f))] + pv._palm_rows()
    d = pd.DataFrame(rows)
    d = d[d.split.between(30, 39) & d.dataset.isin(pf.DS)]
    d = d[d.kind.isin(["palm", "palm_module"]) | ((d.kind == "practice") & (d.rule == "bh10"))]
    per = d.groupby(["kind", "method", "dataset"])[["cov", "fpr_null", "tpr_t", "auroc"]].mean()
    t = per.groupby(["kind", "method"]).mean()
    fb = per.reset_index()
    t["fpr_blood"] = fb[fb.dataset.isin(pf.PBMC)].groupby(["kind", "method"]).fpr_null.mean()
    t["fpr_cell_lines"] = fb[fb.dataset.isin(pf.CELL)].groupby(["kind", "method"]).fpr_null.mean()
    t["n_datasets"] = per.groupby(["kind", "method"]).size()
    palm = d[d.kind == "palm"].set_index(["dataset", "split"]).dropna(subset=["tpr_t"])
    diff = {}
    for m in ("toast", "tca", "bmind", "enigma"):
        o = d[(d.kind == "practice") & (d.method == m)].set_index(["dataset", "split"]).dropna(subset=["tpr_t"])
        idx = o.index.intersection(palm.index)
        r = ka.paired_test(palm.loc[idx, "tpr_t"].values, o.loc[idx, "tpr_t"].values)
        diff[m] = "%+.3f [%+.3f, %+.3f] (n = %d)" % (r["diff"], r["lo"], r["hi"], r["n"])
    return t.round(3), diff


def st4():
    """Run time (wall clock, 4 threads): runtime_scaling.py cohorts (Kang split 30 resampled, N = 50-1000) and the
    deconvolution engines' median per held-out run (dev_bench model rows)."""
    import glob as g, json
    rows = []
    for f in sorted(g.glob(os.path.join(ROOT, "benchmarks", "dev", "runtime", "runtime_N*.json")), key=lambda x: int(x.split("_N")[1][:-5])):
        j = json.load(open(f))
        rows.append({"N": j["n"], "PALM v5 (PALM-lite, whole pipeline)": j["palm_lite_v5"], "PALM diff (fast)": j["diff"],
                     "PALM joint NB fit (optional; fractions only)": j["palm_joint"], "TOAST": j["toast"], "TCA": j["tca"],
                     "bMIND": j["bmind"], "ENIGMA": j["enigma"]})
    t = pd.DataFrame(rows).set_index("N").round(0)
    eng = {}
    for m, lab in (("instaprism", "InstaPrism"), ("bayesprism", "BayesPrism"), ("cibersort", "CIBERSORT")):
        v = [x["runtime"] for f in g.glob(os.path.join(ROOT, "benchmarks", "dev", "*", "s3?__%s.json" % m))
             for x in json.load(open(f)) if x.get("row") == "model" and x.get("runtime") is not None]
        if v:
            eng[lab] = "median %.0f s per held-out run (n = %d)" % (np.median(v), len(v))
    return t, eng


def st5():
    """Frozen v5 rows (joint NB fractions; causal_loop rows named v5_joint, from the development repository) vs v5
    (PALM-lite) on the four datasets whose fraction engine changed;
    per dataset means and paired differences over dataset x split (95% bootstrap CI)."""
    import glob as g, json
    import causal_loop as cl
    rows = []
    for ds in ("kang", "mcf_ida", "mcf_tram", "zhang"):
        for s in range(30, 40):
            for est, lab in (("v5_joint", "joint"), ("v5", "lite")):
                j = json.load(open(os.path.join(cl.OUT, "%s__s%d__%s.json" % (ds, s, est))))
                rows.append(dict(dataset=ds, split=s, fractions=lab, cov=j["cov"], fpr_null=j.get("fpr_null"),
                                 tpr_t=j.get("tpr_t"), auroc=j.get("auroc"), r=j.get("r"), width=j.get("width")))
    d = pd.DataFrame(rows)
    per = d.groupby(["dataset", "fractions"])[["cov", "fpr_null", "tpr_t", "auroc", "r"]].mean().round(3)
    rng = np.random.default_rng(0)
    diffs = {}
    for k in ("cov", "fpr_null", "tpr_t", "auroc", "r"):
        p = d.pivot_table(index=["dataset", "split"], columns="fractions", values=k).dropna()
        x = (p["lite"] - p["joint"]).values
        bs = [rng.choice(x, len(x)).mean() for _ in range(4000)]
        diffs[k] = "%+.3f [%+.3f, %+.3f] (n = %d)" % (x.mean(), *np.percentile(bs, [2.5, 97.5]), len(x))
    return per, diffs


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    st1().to_csv(os.path.join(OUT, "ST1_heldout_per_dataset.csv"))
    shutil.copy(os.path.join(ROOT, "benchmarks", "dev", "association_heldout_score.txt"),
                os.path.join(OUT, "ST2_association_heldout.txt"))
    fa = os.path.join(ROOT, "benchmarks", "dev", "fraction_accuracy", "summary.csv")
    if os.path.exists(fa):
        shutil.copy(fa, os.path.join(OUT, "ST3_fraction_accuracy.csv"))
    t1b, d1b = st1b()
    t1b.to_csv(os.path.join(OUT, "ST1b_pipelines_summary.csv"))
    with open(os.path.join(OUT, "ST1b_pipelines_summary.txt"), "w", encoding="utf-8") as fh:
        fh.write("Held-out 30-39, per pipeline (dataset means, then mean; BayesPrism on 5 datasets)\n\n%s\n\n"
                 "PALM minus tool, power on the known program, own thresholds, paired [95%% CI]:\n%s\n" % (
                     t1b.to_string(), "\n".join("  %-7s %s" % kv for kv in d1b.items())))
    t4, eng = st4()
    t4.to_csv(os.path.join(OUT, "ST4_runtime.csv"))
    with open(os.path.join(OUT, "ST4_runtime.txt"), "w", encoding="utf-8") as fh:
        fh.write("Wall-clock seconds, 4 threads, one laptop CPU; cohorts resampled from Kang split 30\n\n%s\n\n%s\n" % (
            t4.to_string(), "\n".join("%s: %s" % kv for kv in eng.items())))
    import glob as _g
    if not _g.glob(os.path.join(ROOT, "benchmarks", "dev", "causal_loop", "*__v5_joint.json")):
        print("ST5 skipped: needs the frozen joint-fraction rows (<ds>__s<k>__v5_joint.json), which come from the "
              "development repository; the numbers are in docs/results.md section 8")
        raise SystemExit(0)
    per, diffs = st5()
    per.to_csv(os.path.join(OUT, "ST5_joint_vs_v5f.csv"))
    with open(os.path.join(OUT, "ST5_joint_vs_v5f.txt"), "w", encoding="utf-8") as fh:
        fh.write("Frozen v5 (joint NB fractions) vs reported v5f (PALM-lite), held-out splits 30-39; post-hoc engine "
                 "change\n\n%s\n\nlite minus joint, paired over dataset x split [95%% bootstrap CI]:\n%s\n" % (
                     per.to_string(), "\n".join("  %-9s %s" % kv for kv in diffs.items())))
    print(pd.read_csv(os.path.join(OUT, "ST1_heldout_per_dataset.csv"), index_col=0).iloc[:, :5].to_string())
