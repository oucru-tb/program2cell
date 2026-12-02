"""Current practice on COMBAT real bulk (2026-11-26, "complete the comparison"): the same benchmark, bulks and
single-cell truth as combat_v5.py (sepsis vs healthy volunteers, held-out splits 30-39, 7 cell types x 7 PROGENy
programs = 49 pairs), with the cell-type-specific DE tools TOAST, TCA, bMIND and ENIGMA on NNLS fractions (gene log
fold changes -> per-type ULM p, calls at p < 0.1 and BH q < 0.1, as practice_vs_palm). PALM v5 rows are read from
benchmarks/dev/combat_v5/ (same splits, bulks and truth).
Usage: python combat_practice.py SPLITS        -> benchmarks/dev/combat_practice/sepsis__s{split}.json
       python combat_practice.py summary [SPLITS]
"""
import glob, json, os, sys, time
import numpy as np, pandas as pd, scipy.sparse as sp

ROOT = os.environ.get("PROGRAM2CELL_DATA", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # data, benchmarks/, results/
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import causal_loop as cl
import combat_common as cr
import program2cell as pb
from program2cell.compare.activity import effects_from_logfc
from program2cell.compare.methods import nnls_fractions
from program2cell.compare.base import run_command, find_rscript, safe_names
from practice_vs_palm import ulm_p, bh, practice_test

OUT = os.path.join(ROOT, "benchmarks", "dev", "combat_practice")
METHODS = ["toast", "tca", "bmind", "enigma"]
# standard workflow (added 2026-12-01): deconvolution -> per-type program activity -> t-test (practice_vs_palm C1)
DECONV = ["instaprism", "bayesprism"]
ALL = METHODS + DECONV
BULKS = ["real", "real_offset"]


def run_csde(method, inp, bulk, T, pi, wd):
    os.makedirs(wd, exist_ok=True)
    fwd, back = safe_names(inp.cell_types, "ct")
    pd.DataFrame(pi, index=inp.samples, columns=[fwd[c] for c in inp.cell_types]).to_csv(os.path.join(wd, "fractions.csv"))
    b = bulk.reindex(inp.genes)[inp.samples]
    (b / b.sum(0) * 1e6).to_csv(os.path.join(wd, "bulk_cpm.csv"), index_label="gene")
    pd.Series(np.asarray(T).astype(int), index=inp.samples, name="T").to_csv(os.path.join(wd, "design.csv"))
    pd.DataFrame(np.asarray(inp.B).T * 1e6, index=inp.genes, columns=[fwd[c] for c in inp.cell_types]).to_csv(
        os.path.join(wd, "profile_cpm.csv"), index_label="gene")
    run_command([find_rscript(), os.path.join(ROOT, "src", "program2cell", "compare", "R", "run_csde.R"), wd, method],
                wd, method, timeout=7200)
    lfc = pd.read_csv(os.path.join(wd, "logfc.csv"), index_col=0).rename(columns=back)
    lfc = lfc.reindex(index=list(inp.genes), columns=list(inp.cell_types)).values.T
    return effects_from_logfc(lfc, inp), ulm_p(lfc, np.asarray(inp.Gmat))


def run_deconv(method, b, inp, Y, T, wd):
    """InstaPrism / BayesPrism on the reference donors' pseudo-bulk rows (as dev_bench), then a Welch t-test of
    each type's program activity (one specimen per test person). Returns effects, p (C, P)."""
    from program2cell import compare
    rr = b.reference_rows
    data = compare.CompareData(bulk=Y, sc_counts=rr["counts"], sc_genes=b.reference.genes, sc_cell_types=rr["cell_types"],
                               sc_donors=rr["donors"], inputs=inp, programs=cl.db._programs(pb, "progeny7"),
                               treatment=b.treatment, workdir=wd)
    res, err = compare.run_method(method, data, n_cores=4, max_cells_per_type=1000)
    import shutil
    shutil.rmtree(wd, ignore_errors=True)                  # per-type expression files are large (disk)
    if res is None:
        raise RuntimeError(err)
    eff, _, _, p = practice_test(np.asarray(res.activity), T, np.asarray(Y.columns).astype(str))
    return eff, p


def cscore(e, calls, b):
    ws = [np.corrcoef(e[:, p], b[:, p])[0, 1] for p in range(b.shape[1]) if b[:, p].std() >= 0.05]
    return dict(within_r=float(np.nanmean(ws)) if ws else None, null_calls=int((calls & (np.abs(b) < 0.05)).sum()),
                wrong_sign=int((calls & (np.sign(e) != np.sign(b))).sum()), calls=int(calls.sum()),
                right_big=int((calls & (np.abs(b) >= 0.1) & (np.sign(e) == np.sign(b))).sum()),
                r=float(np.corrcoef(np.nan_to_num(e).ravel(), b.ravel())[0, 1]))


def run(splits, contrast="sepsis"):
    import anndata as ad
    from program2cell.core import PseudobulkTable, make_benchmark
    os.makedirs(OUT, exist_ok=True)
    table = PseudobulkTable.from_h5ad(os.path.join(cr.D, "combat_sc_pseudobulk_%s.h5ad" % contrast), {}, cr.TYPES)
    bk = ad.read_h5ad(os.path.join(cr.D, "combat_bulk.h5ad"))
    bk = bk[bk.obs["paired"].values & ~bk.obs_names.duplicated()]
    bulk_all = pd.DataFrame(sp.csr_matrix(bk.X).toarray().T, index=bk.var_names, columns=bk.obs_names)
    prog = cl.db._programs(pb, "progeny7")
    for split in splits:
        f = os.path.join(OUT, "%s__s%d.json" % (contrast, split))
        old = json.load(open(f)) if os.path.exists(f) else {}
        if old and all(m in old.get(n, {}) for n in BULKS for m in ALL):
            continue
        b = make_benchmark(table, cell_types=cr.TYPES, min_cells=20, seed=split, truth_split=True,
                           contrast=("arm", "T", "C"), n_test=cr.CONTRASTS[contrast][2])
        specs = list(b.bulk.columns)
        genes = [g for g in b.bulk.index if g in bulk_all.index]
        test_donors = set(b.meta["donor_id"].astype(str))
        other = [s for s in bulk_all.columns if s.split("|")[0] not in test_donors]
        off = cr._offsets(bulk_all, table, other, genes)
        real = bulk_all.loc[genes, specs]
        corr = (real.T / np.exp2(off.clip(-8, 8)).values).T
        corr = corr / corr.sum(0) * real.sum(0)
        bulks = {"real": real, "real_offset": corr.round()}
        out = dict(contrast=contrast, split=split)
        for name, Y in bulks.items():
            inp = pb.prepare_inputs(Y, b.reference, prog, treatment=b.treatment, max_genes=1000)
            T = np.asarray(inp.T)
            beta = np.asarray(pb.core.contrast(T)(b.truth(inp)["delta"]))
            pi = nnls_fractions(np.asarray(inp.Y, float), np.asarray(inp.B, float))
            res = old.get(name, dict(beta=beta.tolist()))
            for m in [m for m in ALL if m not in res]:
                t0 = time.time()
                wd = os.path.join(ROOT, "benchmarks", "dev", "work", "combat", "s%d" % split, name, m)
                try:
                    eff, p = (run_deconv(m, b, inp, Y, T, wd) if m in DECONV else run_csde(m, inp, Y, T, pi, wd))
                except Exception as e:
                    print("[%s] s%d %s %s FAILED %s" % (time.strftime("%H:%M"), split, name, m, str(e)[-300:]), flush=True)
                    continue
                res[m] = dict(effects=np.nan_to_num(eff).tolist(), p=np.nan_to_num(p, nan=1.0).tolist(),
                              seconds=time.time() - t0)
                for rule, calls in (("p10", p < 0.1), ("bh10", bh(p) < 0.1)):
                    res[m][rule] = cscore(eff, np.nan_to_num(calls, nan=False).astype(bool), beta)
                s = res[m]["bh10"]
                print("[%s] s%d %-11s %-6s bh10 calls %d null %d wrong %d rightbig %d within %.2f (%.0fs)" % (
                    time.strftime("%H:%M"), split, name, m, s["calls"], s["null_calls"], s["wrong_sign"],
                    s["right_big"], s["within_r"] or np.nan, res[m]["seconds"]), flush=True)
            out[name] = res
        json.dump(out, open(f, "w"))


def summary(contrast="sepsis", splits=None):
    fs = sorted(glob.glob(os.path.join(OUT, "%s__s*.json" % contrast)))
    sp_ = lambda f: int(os.path.basename(f).split("__s")[1].split(".")[0])
    if splits is not None:
        fs = [f for f in fs if sp_(f) in splits]
    rows = []
    keys = ["within_r", "r", "calls", "null_calls", "wrong_sign", "right_big"]
    for f in fs:
        o = json.load(open(f))
        pv = os.path.join(ROOT, "benchmarks", "dev", "combat_v5", os.path.basename(f))
        v5 = json.load(open(pv)) if os.path.exists(pv) else None
        for name in BULKS:
            if v5 is not None:
                s = v5[name]["v5"]
                rows.append(dict(split=o["split"], bulk=name, method="palm_v5", rule="palm", **{k: s.get(k) for k in keys}))
            for m in ALL:
                if m in o.get(name, {}):
                    for rule in ("p10", "bh10"):
                        rows.append(dict(split=o["split"], bulk=name, method=m, rule=rule, **o[name][m][rule]))
    df = pd.DataFrame(rows)
    t = df.groupby(["bulk", "method", "rule"], sort=False)[keys].mean()
    t.insert(0, "n_splits", df.groupby(["bulk", "method", "rule"], sort=False).size())
    print("COMBAT %s real bulk vs single-cell truth; per-split means, calls are counts of 49 pairs" % contrast)
    print(t.round(2).to_string())
    return t


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(splits=cl.db._splits(sys.argv[2]) if len(sys.argv) > 2 else None)
    else:
        run(cl.db._splits(sys.argv[1]))
