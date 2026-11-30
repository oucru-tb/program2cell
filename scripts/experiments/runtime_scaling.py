"""Run time and scaling (2026-11-30, Paper 1 software summary / reviewer install).

Bulk cohorts of N = 50, 150, 300, 1000 samples built from the Kang held-out split 30 bulk (samples resampled with
replacement, counts Poisson-resampled, treatment kept per resampled sample), same reference, programs (PROGENy 7)
and calibration as the benchmark. Timed, wall clock, one process, OMP threads = THREADS (default 4):
  palm_lite_v5   PALM-lite fractions + program_deconvolution(estimator="v5") (the default recipe)
  palm_joint     run_palm_fast(likelihood="nb") fractions (the full PALM fit), not including the effect step
  diff           program_deconvolution(estimator="diff"), the fast setting
  toast, tca, bmind, enigma   cell-type-specific DE through compare/R/run_csde.R on NNLS fractions
InstaPrism needs the single-cell reference cells; its time per run is taken from the held-out runs (dev_bench json).
Usage: python runtime_scaling.py run [N_LIST]   |   python runtime_scaling.py summary
Output: benchmarks/dev/runtime/runtime_N{n}.json
"""
import json, os, sys, time, glob
import numpy as np, pandas as pd

ROOT = "C:/Users/duy.pham/Documents/dev/program2cell"
sys.path.insert(0, os.path.join(ROOT, "scripts", "experiments"))
OUT = os.path.join(ROOT, "benchmarks", "dev", "runtime")
SIZES = [50, 150, 300, 1000]
SKIP_JOINT_ABOVE = int(os.environ.get("SKIP_JOINT_ABOVE", "1000"))


PAPER_JOINT = dict(activity="common", use_m=False, num_warmup=500, num_samples=500, chains=2, target_accept=0.95,
                   check=False)


def _pi_rhat(pi, chains=2):
    """split R-hat of the fraction draws (draws, N, C), chains stored one after another: max, median, share > 1.05."""
    D = pi.shape[0] // chains * chains
    x = pi[:D].reshape(chains, D // chains, -1)
    h = x.shape[1] // 2
    s = np.concatenate([x[:, :h], x[:, h:2 * h]], 0)
    W = s.var(1, ddof=1).mean(0)
    B = h * s.mean(1).var(0, ddof=1)
    r = np.sqrt(((h - 1) / h * W + B / h) / np.maximum(W, 1e-300))
    return dict(max=float(np.nanmax(r)), median=float(np.nanmedian(r)), share_above_1_05=float(np.nanmean(r > 1.05)))


def cohort(inp0, Y0, T0, n, seed=0):
    rng = np.random.default_rng(seed + n)
    idx = rng.integers(0, Y0.shape[1], n)
    Y = pd.DataFrame(rng.poisson(Y0.values[:, idx]), index=Y0.index, columns=["s%d" % i for i in range(n)])
    return Y, np.asarray(T0)[idx]


def run(sizes):
    import causal_loop as cl
    import program2cell as pb
    from program2cell.compare.methods import nnls_fractions
    from combat_practice import run_csde
    os.makedirs(OUT, exist_ok=True)
    pb_, inp0, T0, beta, truth, src, fsrc, cal, donors = cl._setup("kang", 30)
    Y0 = pd.DataFrame(np.asarray(inp0.Y, float).T, index=list(inp0.genes), columns=list(inp0.samples))
    ref = cl.db._benchmark(cl.db._table(cl.db.DATASETS["kang"]), cl.db.DATASETS["kang"], 30).reference
    prog = cl.db._programs(pb, "progeny7")
    for n in sizes:
        f = os.path.join(OUT, "runtime_N%d.json" % n)
        res = json.load(open(f)) if os.path.exists(f) else dict(n=n, threads=os.environ.get("OMP_NUM_THREADS"))
        Y, T = cohort(inp0, Y0, T0, n)
        inp = pb.prepare_inputs(Y, ref, prog, treatment=pd.Series(T, index=Y.columns), max_genes=1000)
        steps = []
        if "palm_lite_v5" not in res:
            steps.append(("palm_lite_v5", lambda: pb.program_deconvolution(inp, cal, engine="lite", treatment=T,
                                                                          estimator="v5", seed=0)))
        if "diff" not in res:
            steps.append(("diff", lambda: pb.program_deconvolution(inp, cal, engine="lite", treatment=T,
                                                                  estimator="diff", seed=0)))
        if "palm_joint" not in res and n <= SKIP_JOINT_ABOVE:
            steps.append(("palm_joint", lambda: pb.run_palm_fast(inp, likelihood="nb")))
        if "palm_joint_paper" not in res and n <= SKIP_JOINT_ABOVE:
            # the settings behind the paper's joint fits (dev_bench BASE + "joint nb"), with convergence recorded
            def joint_paper():
                r = pb.run_palm_fast(inp, likelihood="nb", **PAPER_JOINT)
                try:
                    res["palm_joint_paper_problems"] = list(r.diagnostics()["problems"]) + (
                        ["stage 1: %d samples did not reach their mode" % r.draws["stage1"]["n_not_converged"]]
                        if r.draws["stage1"]["n_not_converged"] else [])
                except Exception as e:
                    res["palm_joint_paper_problems"] = "diagnostics failed: %r" % e
                pi = np.asarray(r.draws["pi"])
                res["palm_joint_paper_pi_rhat"] = _pi_rhat(pi)
            steps.append(("palm_joint_paper", joint_paper))
        pi = nnls_fractions(np.asarray(inp.Y, float), np.asarray(inp.B, float))
        for m in ("toast", "tca", "bmind", "enigma"):
            if m not in res:
                steps.append((m, (lambda m=m: run_csde(m, inp, Y, T, pi, os.path.join(ROOT, "benchmarks", "dev", "work",
                                                                                    "runtime", "N%d" % n, m)))))
        for name, fn in steps:
            t0 = time.time()
            try:
                fn()
                res[name] = time.time() - t0
            except Exception as e:
                res[name] = None
                res[name + "_error"] = str(e)[-300:]
            print("[%s] N=%d %-13s %s" % (time.strftime("%H:%M"), n, name,
                                          "%.0fs" % res[name] if res[name] is not None else "FAILED"), flush=True)
            json.dump(res, open(f, "w"), indent=1)


def summary():
    rows = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(OUT, "runtime_N*.json")))]
    df = pd.DataFrame(rows).set_index("n").sort_index()
    cols = [c for c in ("palm_lite_v5", "diff", "palm_joint", "palm_joint_paper", "toast", "tca", "bmind", "enigma") if c in df]
    print("wall-clock seconds (threads %s)" % df.threads.iloc[0])
    print(df[cols].astype(float).round(0).to_string())
    # InstaPrism from the held-out benchmark runs (per run, its sample count)
    ip = []
    for f in glob.glob(os.path.join(ROOT, "benchmarks", "dev", "*", "s3?__instaprism.json")):
        j = json.load(open(f))
        j = j[0] if isinstance(j, list) and j else j
        sec = j.get("runtime") if isinstance(j, dict) else None
        if sec:
            ip.append(dict(dataset=f.split(os.sep)[-2], seconds=sec))
    if ip:
        print("\nInstaPrism, held-out runs: median %.0fs per run (%d runs)" % (pd.DataFrame(ip).seconds.median(), len(ip)))


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary()
    else:
        run([int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else SIZES)
