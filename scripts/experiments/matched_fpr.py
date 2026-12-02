"""Power at a matched false-call rate (post-hoc, held-out splits 30-39; no refits).

Each pipeline's calls depend on its own threshold (BH q < 0.1, or PALM's calibrated interval). Here every pipeline,
PALM included, is given an oracle threshold chosen from the truth: per dataset, the threshold that makes the rate
of calls on truly null pairs (|true change| < 0.05, all programs; pooled over the dataset's splits) equal to alpha.
Power is then the share of known-program pairs with |true change| >= 0.1 called with the right sign (as
causal_loop.score's tpr_t). Oracle tuning is not available to a user, so it favours whichever method is
miscalibrated; it asks only whether a method's ranking statistic separates real from null changes.

Ranking statistic: practice and cell-type-specific DE tools: -log10 p of their own test (practice_vs_palm:
t-test on per-type activity; ULM of the gene log fold changes). PALM: |effect| / distance from the effect to the
interval bound on the side of 0 (so |t| > 1 <=> PALM's call).

Usage: python matched_fpr.py run [SPLITS]   (writes benchmarks/dev/matched_fpr/<ds>__s<k>.npz, restart-safe)
       python matched_fpr.py summary
"""
import glob, json, os, sys, time
import numpy as np, pandas as pd

ROOT = "C:/Users/duy.pham/Documents/dev/program2cell"
sys.path.insert(0, os.path.join(ROOT, "scripts", "experiments"))
import causal_loop as cl
import practice_vs_palm as pv

OUT = os.path.join(ROOT, "benchmarks", "dev", "matched_fpr")
# v5f (2026-12-01): freeze v5 with PALM-lite fractions on every dataset (v5_lite rows for Kang, Zhang, McFarland,
# whose stored v5 rows used joint NB fractions; the stored v5 rows elsewhere already used PALM-lite)
PALM_EST = os.environ.get("PALM_EST", "v5f")
PRACTICE = ("instaprism", "bayesprism", "cibersort", "reallocation", "naive")
ALPHAS = (0.022, 0.05, 0.10)
LABEL = {"palm": "PALM (v5)", "instaprism": "InstaPrism + score",
         "bayesprism": "BayesPrism + score", "cibersort": "CIBERSORT + score",
         "reallocation": "NNLS + score", "naive": "Bulk score", "toast": "TOAST + ULM", "tca": "TCA + ULM",
         "bmind": "bMIND + ULM", "enigma": "ENIGMA + ULM"}


def _datasets():
    return sorted({os.path.basename(f).split("__s")[0] for f in glob.glob(os.path.join(pv.OUT, "*__s3?__instaprism__practice.json"))})


def _light_setup(dsn, split):
    """causal_loop._setup without the calibration set (not needed here)."""
    import program2cell as pb
    ds = cl.db.DATASETS[dsn]
    table = cl.db._table(ds)
    prog = cl.db._programs(pb, "progeny7")
    b = cl.db._benchmark(table, ds, split)
    inp = pb.prepare_inputs(b.bulk, b.reference, prog, treatment=b.treatment, max_genes=1000)
    T = np.asarray(inp.T)
    beta = pb.core.contrast(T)(b.truth(inp)["delta"])
    return inp, T, beta, b.meta["donor_id"].astype(str).values


def _palm_stat(a):
    e, lo, hi = (np.asarray(a[k], float) for k in ("effects", "lo", "hi"))
    d = np.where(e >= 0, e - lo, hi - e)
    return np.abs(e) / np.maximum(d, 1e-12), e


def run(splits):
    """Restart-safe: an existing npz keeps its competitor statistics; PALM's statistic is always refreshed from
    the PALM_EST rows, and competitors added later (e.g. bayesprism) are filled in."""
    os.makedirs(OUT, exist_ok=True)
    for dsn in _datasets():
        for split in splits:
            f = os.path.join(OUT, "%s__s%d.npz" % (dsn, split))
            pf = [os.path.join(cl.OUT, "%s__s%d__%s%s.json" % (dsn, split, PALM_EST, s)) for s in ("_pair", "")]
            pf = [p for p in pf if os.path.exists(p)]
            if not pf:
                continue
            t0 = time.time()
            out = dict(np.load(f)) if os.path.exists(f) else {}
            a = json.load(open(pf[0]))["arrays"]
            out["palm__stat"], out["palm__eff"] = _palm_stat(a)
            todo = [m for m in PRACTICE + pv.CSDE if m + "__stat" not in out
                    and os.path.exists(os.path.join(pv.DEV, dsn, "s%d__%s.npz" % (split, m)))]
            if todo or "beta" not in out:
                inp, T, beta, donors = _light_setup(dsn, split)
                ct, pg = list(inp.cell_types), list(inp.programs)
                assert list(a["cell_types"]) == ct and list(a["programs"]) == pg
                out["beta"] = beta
            for m in todo:
                z = np.load(os.path.join(pv.DEV, dsn, "s%d__%s.npz" % (split, m)))
                try:
                    if m in pv.CSDE:
                        eff = z["model__effects"]
                        lfc = pd.read_csv(os.path.join(pv.DEV, "work", dsn, "s%d" % split, m, "logfc.csv"), index_col=0)
                        if list(lfc.columns) == ["ct%d" % i for i in range(len(ct))]:
                            lfc.columns = ct
                        p = pv.ulm_p(lfc.reindex(index=list(inp.genes), columns=ct).values.T, np.asarray(inp.Gmat))
                    else:
                        eff, _, _, p = pv.practice_test(z["%s__activity" % pv.ACTIVITY[m]], T, donors)
                except (KeyError, FileNotFoundError) as err:
                    print("  %s s%d %s skipped: %r" % (dsn, split, m, err), flush=True)
                    continue
                out[m + "__stat"] = -np.log10(np.clip(np.nan_to_num(p, nan=1.0), 1e-300, 1))
                out[m + "__eff"] = np.asarray(eff, float)
            np.savez(f, **out)
            if todo:
                print("[%s] %s s%d: added %s (%.0fs)" % (time.strftime("%H:%M"), dsn, split, ",".join(todo),
                                                       time.time() - t0), flush=True)


def _load():
    recs = []
    for f in sorted(glob.glob(os.path.join(OUT, "*.npz"))):
        dsn, s = os.path.basename(f)[:-4].rsplit("__s", 1)
        z = np.load(f)
        recs.append((dsn, int(s), dict(z)))
    return recs


def summary():
    from program2cell.compare import known_answer as ka
    recs = _load()
    methods = ["palm"] + [m for m in PRACTICE + pv.CSDE if any(m + "__stat" in z for _, _, z in recs)]
    rows = []
    for dsn in sorted({r[0] for r in recs}):
        known = cl.KNOWN.get(dsn)
        sub = [(s, z) for d, s, z in recs if d == dsn]
        for m in methods:
            have = [(s, z) for s, z in sub if m + "__stat" in z]
            if not have:
                continue
            null_stats = np.concatenate([z[m + "__stat"][np.abs(z["beta"]) < 0.05] for _, z in have])
            # programs: known-program column index (same program list in every split)
            for alpha in ALPHAS:
                # oracle threshold: the largest null rate <= alpha (calls are stat > thr)
                srt = np.sort(null_stats)[::-1]
                k = int(np.floor(alpha * len(srt)))
                thr = srt[k] if k < len(srt) else -np.inf
                for s, z in have:
                    st, e, beta = z[m + "__stat"], z[m + "__eff"], z["beta"]
                    calls = st > thr
                    nul = np.abs(beta) < 0.05
                    r = dict(dataset=dsn, split=s, method=m, alpha=alpha,
                             fpr_null=float(calls[nul].mean()) if nul.any() else np.nan, tpr_t=np.nan)
                    if known is not None:
                        a = json.load(open(glob.glob(os.path.join(cl.OUT, "%s__s%d__%s*.json" % (dsn, s, PALM_EST)))[0]))["arrays"]
                        if known["program"] in a["programs"]:
                            j = list(a["programs"]).index(known["program"])
                            clear = np.abs(beta[:, j]) >= cl.R_MIN_EFFECT
                            if clear.any():
                                r["tpr_t"] = float((calls[:, j] & (np.sign(e[:, j]) == np.sign(beta[:, j])))[clear].mean())
                    rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "matched_fpr_rows.csv"), index=False)
    pd.set_option("display.width", 250)
    print("Power at a matched false-call rate (oracle threshold per dataset, held-out splits 30-39)\n")
    print("datasets: %d (%d with a known program); splits per dataset up to 10\n"
          % (df.dataset.nunique(), df.dropna(subset=["tpr_t"]).dataset.nunique()))
    for alpha in ALPHAS:
        d = df[df.alpha == alpha]
        t = d.groupby(["method", "dataset"])[["fpr_null", "tpr_t"]].mean().groupby("method").mean()
        t.insert(0, "runs", d.groupby("method").size())
        t = t.reindex(methods)
        palm = d[d.method == "palm"].set_index(["dataset", "split"])
        diffs = []
        for m in methods[1:]:
            o = d[d.method == m].set_index(["dataset", "split"]).dropna(subset=["tpr_t"])
            idx = o.index.intersection(palm.dropna(subset=["tpr_t"]).index)
            r = ka.paired_test(palm.loc[idx, "tpr_t"].values, o.loc[idx, "tpr_t"].values)
            diffs.append("%+.3f [%+.3f, %+.3f] n=%d" % (r["diff"], r["lo"], r["hi"], r["n"]))
        t["PALM minus it, power [95% CI]"] = [""] + diffs
        t.index = [LABEL[m] for m in t.index]
        print("== target null-call rate %.3f (achieved: dataset means)" % alpha)
        print(t.round(3).to_string(), "\n")


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(cl.db._splits(sys.argv[2]) if len(sys.argv) > 2 else range(30, 40))
    else:
        import contextlib, io
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            summary()
        open(os.path.join(OUT, "summary.txt"), "w", encoding="utf-8").write(buf.getvalue())
        print(buf.getvalue())
