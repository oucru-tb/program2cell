"""COMBAT sepsis vs healthy, real whole-blood bulk: which cell-type program changes each workflow reports, pair by
pair, against the single-cell truth from the same people (post-hoc read-out of stored results, no refits; held-out
splits 30-39). Inputs: benchmarks/dev/combat_v5 (PALM v5, combat_v5.py), benchmarks/dev/combat_practice (standard workflow:
InstaPrism / BayesPrism + t-test; cell-type-specific DE tools: TOAST, TCA, bMIND, ENIGMA + ULM), calls at BH q < 0.1.

Per (bulk, method, cell type, program): share of splits with a call, share with a right-sign call, mean true change
(beta, single-cell truth), mean estimate. A "recurrent false finding" is a pair called in >= half of the method's
splits while its true change is small (|mean beta| < 0.05) or of the opposite sign.

Usage: python combat_story.py   -> benchmarks/dev/combat_story/pairs.csv, summary.txt
"""
import glob, json, os, sys
import numpy as np, pandas as pd

ROOT = os.environ.get("PROGRAM2CELL_DATA", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # data, benchmarks/, results/
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from practice_vs_palm import bh

TYPES = ["B", "CD14 Mono", "CD16 Mono", "CD4 T", "CD8 T", "DC", "NK"]
PROGS = "JAK-STAT,NFkB,TNFa,TGFb,Hypoxia,p53,MAPK".split(",")
OUT = os.path.join(ROOT, "benchmarks", "dev", "combat_story")
SPLITS = range(30, 40)
LABEL = {"palm_v5": "PALM v5", "instaprism": "InstaPrism + t-test", "bayesprism": "BayesPrism + t-test",
         "toast": "TOAST", "tca": "TCA", "bmind": "bMIND", "enigma": "ENIGMA"}


def load():
    rec = []                               # (bulk, method, split, effects, calls, beta)
    for s in SPLITS:
        fv = os.path.join(ROOT, "benchmarks", "dev", "combat_v5", "sepsis__s%d.json" % s)
        fp = os.path.join(ROOT, "benchmarks", "dev", "combat_practice", "sepsis__s%d.json" % s)
        v5 = json.load(open(fv)) if os.path.exists(fv) else {}
        pr = json.load(open(fp)) if os.path.exists(fp) else {}
        for bulk in ("real", "real_offset"):
            if bulk in v5:
                r = v5[bulk]["v5"]
                e, lo, hi = (np.asarray(r[k], float) for k in ("effects", "lo", "hi"))
                rec.append((bulk, "palm_v5", s, e, (lo > 0) | (hi < 0), np.asarray(v5[bulk]["beta"], float)))
            for m, r in pr.get(bulk, {}).items():
                if m == "beta":
                    continue
                e, p = np.asarray(r["effects"], float), np.asarray(r["p"], float)
                rec.append((bulk, m, s, e, np.nan_to_num(bh(p) < 0.1, nan=False).astype(bool),
                            np.asarray(pr[bulk]["beta"], float)))
    return rec


def main():
    os.makedirs(OUT, exist_ok=True)
    rec = load()
    rows = []
    for bulk, m in sorted({(r[0], r[1]) for r in rec}):
        sub = [r for r in rec if r[0] == bulk and r[1] == m]
        E = np.stack([r[3] for r in sub]); Cl = np.stack([r[4] for r in sub]); B = np.stack([r[5] for r in sub])
        right = Cl & (np.sign(E) == np.sign(B))
        for c, ct in enumerate(TYPES):
            for p, pg in enumerate(PROGS):
                rows.append(dict(bulk=bulk, method=m, n_splits=len(sub), cell_type=ct, program=pg,
                                 call_rate=Cl[:, c, p].mean(), right_rate=right[:, c, p].mean(),
                                 beta=B[:, c, p].mean(), beta_sd=B[:, c, p].std(), est=E[:, c, p].mean(),
                                 up_calls=(Cl & (E > 0))[:, c, p].mean(), down_calls=(Cl & (E < 0))[:, c, p].mean()))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "pairs.csv"), index=False)
    df["false_recurrent"] = (df.call_rate >= 0.5) & ((df.beta.abs() < 0.05) | (df.right_rate < df.call_rate / 2))
    df["true_recurrent"] = (df.call_rate >= 0.5) & (df.beta.abs() >= 0.1) & (df.right_rate >= df.call_rate / 2)
    lines = []
    pr = lambda *a: lines.append(" ".join(str(x) for x in a))
    pr("COMBAT sepsis vs healthy, real bulk, held-out splits 30-39 (BH q < 0.1; PALM: interval excludes 0)\n")
    pr("True changes (single-cell truth, mean over splits, |beta| >= 0.1):")
    t = df[(df.method == "palm_v5") & (df.bulk == "real_offset")]
    for _, r in t[t.beta.abs() >= 0.1].sort_values("beta").iterrows():
        pr("   %-10s %-8s beta %+.2f (sd %.2f)" % (r.cell_type, r.program, r.beta, r.beta_sd))
    for bulk in ("real", "real_offset"):
        pr("\n== bulk: %s" % bulk)
        pr("%-22s %6s %10s %14s %14s" % ("method", "splits", "calls/split", "recurrent false", "recurrent true"))
        for m in LABEL:
            d = df[(df.bulk == bulk) & (df.method == m)]
            if d.empty:
                continue
            pr("%-22s %6d %10.1f %14d %14d" % (LABEL[m], d.n_splits.iloc[0], d.call_rate.sum(),
                                                 d.false_recurrent.sum(), d.true_recurrent.sum()))
        pr("\n  recurrent false findings (called in >= half the splits; truth small or opposite):")
        f = df[(df.bulk == bulk) & df.false_recurrent].sort_values(["cell_type", "program", "method"])
        for (ct, pg), g in f.groupby(["cell_type", "program"]):
            palm = df[(df.bulk == bulk) & (df.method == "palm_v5") & (df.cell_type == ct) & (df.program == pg)]
            pc = palm.call_rate.iloc[0] if len(palm) else np.nan
            pr("   %-10s %-8s truth %+.2f | %s | PALM calls %.0f%% (est %+.2f)" % (
                ct, pg, g.beta.iloc[0], ", ".join("%s %s %.0f%%" % (LABEL[m], "up" if u >= dn else "down", 100 * cr)
                                                  for m, cr, u, dn in zip(g.method, g.call_rate, g.up_calls, g.down_calls)),
                100 * pc, palm.est.iloc[0] if len(palm) else np.nan))
    txt = "\n".join(lines)
    open(os.path.join(OUT, "summary.txt"), "w").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
