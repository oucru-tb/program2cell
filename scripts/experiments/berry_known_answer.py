"""Re-analysis of published TB claims on real whole blood with a known answer (2026-11-26).

Claims tested (literature search 2026-11-26):
  Berry et al. 2010 Nature: the TB interferon-inducible signature is driven by neutrophils (sorted cells).
  Devlin et al. 2020 J Immunol (CIBERSORT with cytokine-stimulated myeloid signatures, public TB blood): IFN-beta
  specific neutrophil signature reduced in active TB, shared IFN-gamma / IFN-beta response in neutrophils increased.
Data (GEO, GPL6947 Illumina HT-12 V3, same platform for bulk and sorted cells; London UK test set):
  GSE19444 whole blood: active TB 21 vs healthy control 12 (latent TB excluded)
  GSE19443 sorted neutrophils, monocytes, CD4+, CD8+: active TB 7 vs control 4 per type
Known answer: per-type TB - control program effects from the sorted cells, on the same scale as PALM's effects
(gene log fold changes projected on the program weights, compare.activity.effects_from_logfc), with a 90% bootstrap
interval over the sorted samples.
Methods on the whole blood (COMBAT PBMC + neutrophil reference, 8 types, study platform correction):
  PALM freeze v5 (PALM-lite fractions); current practice: TOAST, TCA, bMIND, ENIGMA on NNLS fractions, gene log
  fold changes -> per-type ULM p (practice_vs_palm.ulm_p), calls at p < 0.1 and BH q < 0.1.
Array intensities are used as pseudo-counts (rounded); same platform on both sides, so array compression is shared.
Usage: python berry_known_answer.py [PROG]   (PROG default immune_reactome_innate5) -> results/berry/<PROG>/
"""
import gzip, json, os, sys, time
import numpy as np, pandas as pd

ROOT = "C:/Users/duy.pham/Documents/dev/program2cell"
os.environ.setdefault("REF", "combat")
sys.path.insert(0, os.path.join(ROOT, "scripts", "experiments")); sys.path.insert(0, os.path.join(ROOT, "scripts"))
import run_ptb as rp
import program2cell as pb
from program2cell.core import PseudobulkTable
from program2cell.compare.activity import effects_from_logfc
from program2cell.compare.methods import nnls_fractions
from program2cell.compare.base import run_command, find_rscript, safe_names
from practice_vs_palm import ulm_p, bh

D = os.path.join(ROOT, "data", "berry")
PROG = sys.argv[1] if len(sys.argv) > 1 else "immune_reactome_innate5"
OUT = os.path.join(ROOT, "results", "berry", PROG)
SORTED = {"Neutrophils": "Neutro", "Monocytes": "CD14 Mono", "CD4+ cells": "CD4 T", "CD8+ cells": "CD8 T"}
METHODS = ["toast", "tca", "bmind", "enigma"]


def series(g):
    meta, rows, inside = {}, [], False
    for l in gzip.open(os.path.join(D, "%s_series_matrix.txt.gz" % g), "rt"):
        if l.startswith("!Sample_geo_accession"):
            ids = [x.strip('"\n') for x in l.split("\t")[1:]]
        elif l.startswith("!Sample_source_name_ch1"):
            meta["source"] = [x.strip('"\n') for x in l.split("\t")[1:]]
        elif l.startswith("!Sample_characteristics_ch1") and "illness:" in l:
            meta["illness"] = [x.strip('"\n').split(": ", 1)[-1] for x in l.split("\t")[1:]]
        elif l.startswith("!series_matrix_table_begin"):
            inside = True
        elif l.startswith("!series_matrix_table_end"):
            break
        elif inside:
            rows.append(l.rstrip("\n").split("\t"))
    X = pd.DataFrame([r[1:] for r in rows[1:]], index=[r[0].strip('"') for r in rows[1:]],
                     columns=[c.strip('"') for c in rows[0][1:]]).apply(pd.to_numeric, errors="coerce")
    return X, pd.DataFrame(meta, index=ids)


def to_symbols(X):
    a = pd.read_csv(os.path.join(D, "GPL6947.annot.gz"), sep="\t", skiprows=28, low_memory=False,
                    usecols=["ID", "Gene symbol"]).dropna()
    a = a[~a["Gene symbol"].str.contains("///")].set_index("ID")["Gene symbol"]
    X = X.loc[X.index.intersection(a.index)]
    X = X.assign(sym=a.reindex(X.index).values, m=X.mean(1)).sort_values("m", ascending=False)
    return X.drop_duplicates("sym").set_index("sym").drop(columns="m")       # most intense probe per gene


def truth_effects(S, sm, inp, n_boot=2000, seed=0):
    """Sorted cells -> (C4, P) TB - control effects and 90% bootstrap intervals."""
    rng = np.random.default_rng(seed)
    genes = list(inp.genes)
    S = S.reindex(genes)
    out = {}
    for src, ct in SORTED.items():
        tb = sm.index[(sm.source.str.startswith(src)) & (sm.illness == "PTB")]
        hc = sm.index[(sm.source.str.startswith(src)) & (sm.illness.str.startswith("Control"))]

        def eff(a, b):
            lfc = np.log(S[a].mean(1).clip(lower=1)) - np.log(S[b].mean(1).clip(lower=1))
            return effects_from_logfc(lfc.values[None], inp)[0]
        e = eff(tb, hc)
        bs = np.array([eff(rng.choice(tb, len(tb)), rng.choice(hc, len(hc))) for _ in range(n_boot)])
        out[ct] = dict(effect=e, lo=np.quantile(bs, 0.05, 0), hi=np.quantile(bs, 0.95, 0), n_tb=len(tb), n_hc=len(hc))
    return out


def run_csde(method, inp, bulk, T, pi, wd):
    os.makedirs(wd, exist_ok=True)
    fwd, back = safe_names(inp.cell_types, "ct")
    pd.DataFrame(pi, index=inp.samples, columns=[fwd[c] for c in inp.cell_types]).to_csv(os.path.join(wd, "fractions.csv"))
    cpm = bulk[inp.samples] / bulk[inp.samples].sum(0) * 1e6
    cpm.reindex(inp.genes).to_csv(os.path.join(wd, "bulk_cpm.csv"), index_label="gene")
    pd.Series(T, index=inp.samples, name="T").to_csv(os.path.join(wd, "design.csv"))
    pd.DataFrame(np.asarray(inp.B).T * 1e6, index=inp.genes, columns=[fwd[c] for c in inp.cell_types]).to_csv(
        os.path.join(wd, "profile_cpm.csv"), index_label="gene")
    run_command([find_rscript(), os.path.join(ROOT, "src", "program2cell", "compare", "R", "run_csde.R"), wd, method],
                wd, method, timeout=7200)
    lfc = pd.read_csv(os.path.join(wd, "logfc.csv"), index_col=0).rename(columns=back)
    lfc = lfc.reindex(index=list(inp.genes), columns=list(inp.cell_types)).values.T
    return effects_from_logfc(lfc, inp), ulm_p(lfc, np.asarray(inp.Gmat))


def main():
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    W, wm = series("GSE19444")
    S, sm = series("GSE19443")
    W, S = to_symbols(W), to_symbols(S)
    keep = wm.index[wm.illness.isin(["PTB"]) | wm.illness.str.startswith("Control")]
    T = (wm.loc[keep, "illness"] == "PTB").astype(int).values
    table = PseudobulkTable.from_h5ad(os.path.join(ROOT, "data", "pbmc_ref", rp.REF_FILE), None, rp.TYPES)
    ref = rp.reference_from_table(table, rp.TYPES)
    genes = [g for g in ref.genes if g in set(W.index) and g in set(S.index)]
    Y = W.loc[genes, keep].round().clip(lower=0)
    Yc = pb.correct_platform(Y, ref)
    prog = pb.load_programs(os.path.join(ROOT, "data", PROG + ".csv"))
    inp = pb.prepare_inputs(Yc, ref, prog, treatment=pd.Series(T, index=Yc.columns), max_genes=1000)
    cal = pb.calibration_from_table(table, [], inp.cell_types, inp.genes, inp.Gmat, all_specimens=True, n_folds=3,
                                    min_cells=rp.MIN_CELLS, seed=0)
    truth = truth_effects(S, sm, inp)
    ct, pg = list(inp.cell_types), list(inp.programs)
    rows = []

    def add(method, rule, eff, lo, hi, calls, p=None):
        for c in SORTED.values():
            i = ct.index(c)
            for j, p_ in enumerate(pg):
                tr = truth[c]
                rows.append(dict(method=method, rule=rule, cell_type=c, program=p_, effect=eff[i, j],
                                 lo=np.nan if lo is None else lo[i, j], hi=np.nan if hi is None else hi[i, j],
                                 p=np.nan if p is None else p[i, j], called=bool(calls[i, j]),
                                 truth=tr["effect"][j], truth_lo=tr["lo"][j], truth_hi=tr["hi"][j]))

    r = pb.program_deconvolution(inp, cal, engine="lite", treatment=np.asarray(inp.T), estimator="v5", seed=0)
    lo, hi = r.effects_interval
    add("palm_v5", "palm", np.asarray(r.effects), np.asarray(lo), np.asarray(hi), np.asarray(r.calls))
    pi = nnls_fractions(np.asarray(inp.Y, float), np.asarray(inp.B, float))
    fr = pd.DataFrame(r.fractions, index=inp.samples, columns=ct).assign(T=T)
    fr.to_csv(os.path.join(OUT, "palm_fractions.csv"))
    for m in METHODS:
        try:
            eff, p = run_csde(m, inp, Y.loc[list(inp.genes)], T, pi, os.path.join(OUT, "work", m))
        except Exception as e:                                        # report, keep the others
            print("%s failed: %s" % (m, str(e)[-400:]), flush=True)
            continue
        add(m, "p10", eff, None, None, p < 0.1, p)
        add(m, "bh10", eff, None, None, bh(p) < 0.1, p)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "pairs.csv"), index=False)
    summarise(df)
    json.dump(dict(n_tb=int(T.sum()), n_hc=int((T == 0).sum()), n_genes=len(inp.genes),
                   sorted_n={c: [v["n_tb"], v["n_hc"]] for c, v in truth.items()},
                   palm_mean_fractions=fr.groupby("T").mean().round(3).to_dict(), seconds=time.time() - t0),
              open(os.path.join(OUT, "info.json"), "w"), indent=1, default=str)


def summarise(df):
    """Truth classes from the sorted cells: positive = 90% interval excludes 0 (sign from it); null = interval covers 0
    and |effect| < 0.05. Per method: right-sign calls on positives, calls on nulls, wrong-sign calls, Spearman r."""
    from scipy.stats import spearmanr
    pos = (df.truth_lo > 0) | (df.truth_hi < 0)
    null = ~pos & (df.truth.abs() < 0.05)
    out = []
    for (m, rule), g in df.groupby(["method", "rule"], sort=False):
        gp, gn = g[pos[g.index]], g[null[g.index]]
        out.append(dict(method=m, rule=rule, n_pos=len(gp), right_sign_calls=int((gp.called & (np.sign(gp.effect) == np.sign(gp.truth))).sum()),
                        n_null=len(gn), null_calls=int(gn.called.sum()),
                        wrong_sign_calls=int((g.called & pos[g.index] & (np.sign(g.effect) != np.sign(g.truth))).sum()),
                        calls=int(g.called.sum()), spearman=spearmanr(g.effect, g.truth).correlation,
                        cov=float(((g.truth >= g.lo) & (g.truth <= g.hi)).mean()) if g.lo.notna().any() else np.nan))
    s = pd.DataFrame(out)
    print(s.round(3).to_string(index=False))
    s.to_csv(os.path.join(OUT, "summary.csv"), index=False)


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[2] == "summary":
        summarise(pd.read_csv(os.path.join(OUT, "pairs.csv")))
    else:
        main()
