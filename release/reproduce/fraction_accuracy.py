"""Fraction accuracy per dataset, held-out splits 30-39 (Supplementary Table 3; no PALM refit).

PALM-lite fractions (multinomial EM, the fraction engine of the reported results) are recomputed per split from the
benchmark inputs and scored against the truth's read fractions exactly as compare.score scores the competitors
(RMSE over samples x types; mean per-type Pearson r across samples). Competitor values: dev_bench model rows
(benchmarks/dev/<dataset>/s<k>__<method>.json).

Usage: python fraction_accuracy.py run [SPLITS]   -> benchmarks/dev/fraction_accuracy/<ds>__s<k>.json (restart-safe)
       python fraction_accuracy.py summary        -> benchmarks/dev/fraction_accuracy/summary.csv, summary.txt
"""
import glob, json, os, sys
import numpy as np, pandas as pd
from scipy.stats import pearsonr

ROOT = os.environ.get("PROGRAM2CELL_DATA", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # data, benchmarks/, results/
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "benchmarks", "dev", "fraction_accuracy")
DS = ["mcf_ida", "mcf_tram", "tahoe_enc", "tahoe_gem", "tahoe_rmc", "tahoe_tram",
      "kang", "zhang", "parse_gmcsf", "parse_ifnb", "parse_ifng", "parse_il4", "parse_tnf"]
COMP = [("instaprism", "InstaPrism"), ("bayesprism", "BayesPrism"), ("cibersort", "CIBERSORT"),
        ("reallocation", "NNLS")]


def _score(f, t):
    rs = [pearsonr(f[:, c], t[:, c])[0] for c in range(t.shape[1]) if f[:, c].std() > 0 and t[:, c].std() > 0]
    return dict(rmse=float(np.sqrt(np.mean((f - t) ** 2))), r_type=float(np.mean(rs)) if rs else None)


def run(splits):
    import program2cell as pb
    import causal_loop as cl
    from program2cell.core.realloc import em_fractions
    os.makedirs(OUT, exist_ok=True)
    for dsn in DS:
        ds = cl.db.DATASETS[dsn]
        table = None
        for s in splits:
            f = os.path.join(OUT, "%s__s%d.json" % (dsn, s))
            if os.path.exists(f):
                continue
            table = cl.db._table(ds) if table is None else table
            b = cl.db._benchmark(table, ds, s)
            inp = pb.prepare_inputs(b.bulk, b.reference, cl.db._programs(pb, "progeny7"), treatment=b.treatment,
                                    max_genes=1000)
            t = np.asarray(b.truth(inp)["pi"], float)
            out = dict(dataset=dsn, split=s, palm_lite=_score(np.asarray(em_fractions(inp.Y, inp.B), float), t))
            json.dump(out, open(f, "w"))
            print(dsn, s, out["palm_lite"], flush=True)


def summary():
    rows = []
    for f in glob.glob(os.path.join(OUT, "*__s3?.json")):
        j = json.load(open(f))
        rows.append(dict(dataset=j["dataset"], split=j["split"], method="palm_lite", **j["palm_lite"]))
        for m, _ in COMP:
            g = os.path.join(ROOT, "benchmarks", "dev", j["dataset"], "s%d__%s.json" % (j["split"], m))
            if os.path.exists(g):
                for x in json.load(open(g)):
                    if x.get("row") == "model" and x.get("frac_rmse") is not None:
                        rows.append(dict(dataset=j["dataset"], split=j["split"], method=m, rmse=x["frac_rmse"],
                                         r_type=x.get("frac_r_per_type")))
    d = pd.DataFrame(rows)
    name = dict([("palm_lite", "PALM-lite")] + COMP)
    tab = d.groupby(["dataset", "method"])[["rmse", "r_type"]].mean().unstack("method")
    tab = tab.reindex(DS)
    cols = ["palm_lite"] + [m for m, _ in COMP]
    out = pd.concat({"RMSE": tab["rmse"][cols], "per-type r": tab["r_type"][cols]}, axis=1)
    out.columns = ["%s %s" % (name[m], k) for k, m in out.columns]
    out.loc["Mean (13 datasets)"] = out.mean()
    out = out.round(3)
    out.to_csv(os.path.join(OUT, "summary.csv"))
    best = (tab["rmse"][["palm_lite", "instaprism", "cibersort", "reallocation"]].idxmin(axis=1).value_counts())
    txt = ("Fraction accuracy, held-out splits 30-39 (dataset means; BayesPrism on 5 datasets only)\n\n%s\n\n"
           "Lowest RMSE among PALM-lite / InstaPrism / CIBERSORT / NNLS (13 datasets):\n%s\n"
           % (out.to_string(), best.to_string()))
    open(os.path.join(OUT, "summary.txt"), "w", encoding="utf-8").write(txt)
    print(txt)


if __name__ == "__main__":
    if sys.argv[1] == "run":
        import causal_loop as cl
        run(cl.db._splits(sys.argv[2]) if len(sys.argv) > 2 else range(30, 40))
    else:
        summary()
