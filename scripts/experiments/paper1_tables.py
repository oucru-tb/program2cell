"""Paper 1 supplementary tables from stored held-out results (no refits) -> docs/tables/paper1/.

ST1  per dataset (held-out 30-39): PALM v5 coverage, false-call rate, power, responder AUROC, r with the truth;
     false-call rate and power (BH q < 0.1) of every other pipeline; power at matched false-call rate 0.022.
ST2  association section (held-out 50-59): per-arm metrics (copied from association_compare output).
Usage: python paper1_tables.py
"""
import os, sys, shutil
import numpy as np, pandas as pd
ROOT = "C:/Users/duy.pham/Documents/dev/program2cell"
sys.path.insert(0, os.path.join(ROOT, "scripts", "experiments"))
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


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    st1().to_csv(os.path.join(OUT, "ST1_heldout_per_dataset.csv"))
    shutil.copy(os.path.join(ROOT, "benchmarks", "dev", "association_heldout_score.txt"),
                os.path.join(OUT, "ST2_association_heldout.txt"))
    print(pd.read_csv(os.path.join(OUT, "ST1_heldout_per_dataset.csv"), index_col=0).iloc[:, :5].to_string())
