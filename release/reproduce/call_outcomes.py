"""What PALM's calls are, against the truth (post-hoc, 2026-12-02; held-out splits 30-39, all 13 datasets, no refits).

Per pair: called up / down / not called, and the true beta (benchmarks/dev/matched_fpr/<ds>__s<k>.npz, as
matched_fpr.py). Reports call shares (dataset means, then mean over datasets) and pooled counts: right-sign calls on
true changes (|beta| >= 0.1), wrong-sign calls (sign opposite to beta, |beta| >= 0.05), calls on small or no changes.
Usage: python call_outcomes.py   -> benchmarks/dev/call_outcomes/summary.txt
"""
import glob, json, os
import numpy as np, pandas as pd

ROOT = os.environ.get("PROGRAM2CELL_DATA", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # data, benchmarks/, results/
R = os.path.join(ROOT, "benchmarks", "dev")
OUT = os.path.join(R, "call_outcomes")
PALM_EST = os.environ.get("PALM_EST", "v5")       # release: v5 rows use PALM-lite fractions


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for f in sorted(glob.glob(os.path.join(R, "matched_fpr", "*.npz"))):
        ds, s = os.path.basename(f)[:-4].rsplit("__s", 1)
        beta = np.load(f)["beta"].ravel()
        pf = [p for p in (os.path.join(R, "causal_loop", "%s__s%s__%s%s.json" % (ds, s, PALM_EST, x)) for x in ("_pair", ""))
              if os.path.exists(p)]
        if not pf:
            continue
        a = json.load(open(pf[0]))["arrays"]
        lo, hi = np.asarray(a["lo"], float).ravel(), np.asarray(a["hi"], float).ravel()
        up, dn = lo > 0, hi < 0
        call = up | dn
        sgn = np.where(up, 1, -1)
        big = np.abs(beta) >= 0.1
        rows.append(dict(dataset=ds, split=int(s), pairs=beta.size, up=up.mean(), down=dn.mean(), call=call.mean(),
                         right_big=(call & big & (np.sign(beta) == sgn)).sum(),
                         wrong_sign=(call & (np.abs(beta) >= 0.05) & (np.sign(beta) != sgn)).sum(),
                         calls=call.sum(), true_big=big.sum(), missed_big=(~call & big).sum()))
    df = pd.DataFrame(rows)
    shares = df.groupby("dataset")[["up", "down", "call"]].mean().mean()
    t = df[["pairs", "calls", "right_big", "wrong_sign", "true_big", "missed_big"]].sum()
    txt = ("PALM (%s) calls vs truth, held-out splits 30-39, %d datasets, %d dataset-splits\n\n"
           "Call shares (dataset means, then mean): up %.3f, down %.3f, any %.3f\n\n"
           "Pooled counts: pairs %d, calls %d, right-sign calls on |beta|>=0.1 %d (%.1f%% of calls), "
           "wrong-sign calls (|beta|>=0.05) %d, true changes |beta|>=0.1 %d, of which called %d (%.1f%%)\n"
           % (PALM_EST, df.dataset.nunique(), len(df), shares.up, shares.down, shares.call, t.pairs, t.calls,
              t.right_big, 100 * t.right_big / t.calls, t.wrong_sign, t.true_big, t.true_big - t.missed_big,
              100 * (t.true_big - t.missed_big) / t.true_big))
    open(os.path.join(OUT, "summary.txt"), "w").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
