"""What PALM's non-calls say (post-hoc, 2026-12-01; held-out splits 30-39, all 13 datasets, no refits).

A pair without a call (interval contains 0) is read three ways by its interval: "no change of size >= m" when the
whole interval lies inside (-m, m), otherwise "undetermined". For margins m = 0.1 and 0.2 (both reported, chosen
together): share of non-calls that rule out a change >= m, how often such a pair truly changed by >= m, and where
the true changes PALM misses (|beta| >= 0.1, no call) end up.

Truth beta from benchmarks/dev/matched_fpr/<ds>__s<k>.npz (as matched_fpr.py); PALM rows: PALM_EST (default v5; in the release these use PALM-lite fractions).
Usage: python noncall_informative.py   -> benchmarks/dev/noncall/summary.txt, rows.csv
"""
import glob, json, os
import numpy as np, pandas as pd

ROOT = os.environ.get("PROGRAM2CELL_DATA", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # data, benchmarks/, results/
R = os.path.join(ROOT, "benchmarks", "dev")
OUT = os.path.join(R, "noncall")
PALM_EST = os.environ.get("PALM_EST", "v5")       # release: v5 rows use PALM-lite fractions
MARGINS = (0.1, 0.2)


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for f in sorted(glob.glob(os.path.join(R, "matched_fpr", "*.npz"))):
        ds, s = os.path.basename(f)[:-4].rsplit("__s", 1)
        beta = np.load(f)["beta"]
        pf = [p for p in (os.path.join(R, "causal_loop", "%s__s%s__%s%s.json" % (ds, s, PALM_EST, x)) for x in ("_pair", ""))
              if os.path.exists(p)]
        if not pf:
            continue
        a = json.load(open(pf[0]))["arrays"]
        lo, hi = np.asarray(a["lo"], float), np.asarray(a["hi"], float)
        nc = ~((lo > 0) | (hi < 0))
        missed = nc & (np.abs(beta) >= 0.1)
        for m in MARGINS:
            ruled = nc & (lo > -m) & (hi < m)
            rows.append(dict(dataset=ds, split=int(s), margin=m, noncall_share=nc.mean(),
                             ruled_out_share=ruled.sum() / max(nc.sum(), 1),
                             ruled_out_wrong=((np.abs(beta) >= m) & ruled).sum() / max(ruled.sum(), 1),
                             missed_undetermined=(missed & ~ruled).sum() / max(missed.sum(), 1) if missed.any() else np.nan))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "rows.csv"), index=False)
    per_ds = df.groupby(["margin", "dataset"]).mean(numeric_only=True).drop(columns="split")
    pooled = per_ds.groupby("margin").mean()
    txt = ("PALM (%s) non-calls, held-out splits 30-39, %d datasets (dataset means, then mean over datasets)\n\n%s\n\n"
           "Per dataset:\n%s\n" % (PALM_EST, df.dataset.nunique(), pooled.round(3).to_string(), per_ds.round(3).to_string()))
    open(os.path.join(OUT, "summary.txt"), "w").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
