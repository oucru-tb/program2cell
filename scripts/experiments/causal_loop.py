"""Development loop for causal cell-type effects on real perturbation data with a known answer.

Scoreboard of effect estimators (every engine kept; new ones are added to ESTIMATORS) against targets:
  coverage of 90% effect intervals >= 0.85, correlation with the truth >= 0.9, calls on truly null pairs
  (|true effect| < 0.05, all programs; fpr_null) <= 0.1, and on the known program: responder AUROC >= 0.95,
  responders called with the right sign (TPR) >= 0.9 (fpr: calls among the label-based non-responders,
  reported, not a target: weak real responders count there).
Datasets and known answers:
  mcf_ida   MIX-Seq idasanutlin: p53 up in the TP53-wild-type lines (LNCaP, RCC10RGB, SNU1079) only
  mcf_tram  MIX-Seq trametinib: MAPK down in every line
  kang      IFN-beta: JAK-STAT up in every immune type
  zhang     paclitaxel +- atezolizumab, blood pre vs post: no known answer (coverage and correlation only)
Truth: the treatment contrast of the thinned held-out half's activity (dev_bench). Fractions: the PALM
posterior of the PROGENy-7 fit when it exists, else PALM-lite (recorded).
One json per (dataset, split, estimator) in benchmarks/dev/causal_loop/. Restart-safe.
Usage: python causal_loop.py run DATASETS SPLITS [ESTIMATORS]   |   python causal_loop.py summary [heldout|heldout2|heldout4|heldout5]
"""
import glob, json, os, sys, time
import numpy as np, pandas as pd

ROOT = "C:/Users/duy.pham/Documents/dev/program2cell"
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import dev_bench as db

OUT = os.path.join(ROOT, "benchmarks", "dev", "causal_loop")
KNOWN = {"mcf_ida": dict(program="p53", types=["LNCAPCLONEFGC", "RCC10RGB", "SNU1079"], sign=1),
         "mcf_tram": dict(program="MAPK", types=None, sign=-1),
         "kang": dict(program="JAK-STAT", types=None, sign=1),
         # Tahoe plate 3: responders from the lines' genetics, confirmed by the mean log2 FC of 10 target genes
         # per line (MAPK: DUSP6, SPRY4, ETV4/5 ...; p53: CDKN1A, MDM2, BAX ...) vs DMSO well 1, 2026-11-02:
         # trametinib -2.5..-3.3 in all; dabrafenib -0.39..-0.72 in the BRAF-V600 lines (+0.23..+0.28 in RAS-mutant
         # HOP62, PANC-1: paradoxical activation); adagrasib -0.72..-0.78 in the G12C lines (RKO -0.45 off-target);
         # gemcitabine p53 +0.52..+0.63 in TP53-wt A-172, A549, RKO (LOX-IMVI 0.15; mutant lines up to 0.36);
         # oxaliplatin: no p53 response (no known answer)
         "mcf_ida_shift": dict(program="p53", types=["LNCAPCLONEFGC", "RCC10RGB", "SNU1079"], sign=1),
         "mcf_ida_tight": dict(program="p53", types=["LNCAPCLONEFGC", "RCC10RGB", "SNU1079"], sign=1),
         "mcf_tram_shift": dict(program="MAPK", types=None, sign=-1),
         "mcf_tram_tight": dict(program="MAPK", types=None, sign=-1),
         "tahoe_tram": dict(program="MAPK", types=None, sign=-1),
         "tahoe_dab": dict(program="MAPK", types=["LOX-IMVI", "HT-29", "RKO"], sign=-1),
         "tahoe_adag": dict(program="MAPK", types=["NCI-H2030", "HOP62"], sign=-1),     # 0.05 uM on plate 3: weak
         # RMC-6236: expected RAS-mutant lines only, but at 5 uM MAPK falls in all 9 lines (measured truth -0.13 to
         # -0.32; BRAF-V600 and RAS-wild-type lines too): relabelled shared after seeing split 0 (post hoc)
         "tahoe_rmc": dict(program="MAPK", types=None, sign=-1),
         "tahoe_enc": dict(program="MAPK", types=["LOX-IMVI", "HT-29", "RKO"], sign=-1),             # BRAF V600
         "tahoe_gem": dict(program="p53", types=["A-172", "A549", "RKO"], sign=1)}
TARGETS = dict(cov=(">=", 0.85), r=(">=", 0.9), auroc=(">=", 0.95), tpr_t=(">=", 0.9), fpr_null=("<=", 0.1))
# r is a target only where the truth has effects (max |beta| >= 0.1): with a null truth (zhang) it is noise
R_MIN_EFFECT = 0.1
# name -> program_deconvolution keywords (every estimator stays in the scoreboard)
ESTIMATORS = {"diff": dict(estimator="diff"),
              "ols_pair": dict(estimator="ols", paired=True),
              "unmix": dict(estimator="unmix", unmix_kw=dict(pev=False, misfit=False)),
              "auto": dict(estimator="auto", unmix_kw=dict(pev=False, misfit=False)),                       # since 2026-10-28 18:30 with sim_widen
              "auto_nowiden": dict(estimator="auto", sim_widen=False, unmix_kw=dict(pev=False, misfit=False)),
              "auto_pair": dict(estimator="auto", paired=True, unmix_kw=dict(pev=False, misfit=False)),
              "auto_sim": dict(estimator="auto", sim_widen="replace", unmix_kw=dict(pev=False, misfit=False)),        # simulation-calibrated intervals
              "auto_sim_pair": dict(estimator="auto", sim_widen="replace", paired=True, unmix_kw=dict(pev=False, misfit=False)),
              # 2026-10-28 evening: prediction-error variance + off-program response (misfit) in the intervals
              "unmix_m": dict(estimator="unmix", unmix_kw=dict(pev=True, misfit=True)),
              "auto_m": dict(estimator="auto", unmix_kw=dict(pev=True, misfit=True)),
              "auto_m_pair": dict(estimator="auto", paired=True, unmix_kw=dict(pev=True, misfit=True)),
              "auto_mc": dict(estimator="auto", unmix_kw=dict(pev=True, misfit=True, per_pair=True)),
              # 2026-10-30 (post-freeze development): design check planted like the study's own effects
              "auto_obs": dict(estimator="auto", unmix_kw=dict(pev=True, misfit=True, plant="observed")),
              # 2026-10-30: calibrated programs widened by the absolute leakage error per type (sim_widen="abs")
              "auto_abs": dict(estimator="auto", sim_widen="abs", unmix_kw=dict(pev=True, misfit=True)),
              # 2026-11-03: design check planted with the shared-response model's common effect + unmixed deviations
              "auto_sh": dict(estimator="auto", sim_widen="abs", unmix_kw=dict(pev=True, misfit=True, plant="shared")),
              # 2026-11-03: route = the narrower of the two simulation-calibrated intervals (per program / per pair)
              "auto_w": dict(estimator="auto", sim_widen="abs", unmix_kw=dict(pev=True, misfit=True, choose="width")),
              "auto_wp": dict(estimator="auto", sim_widen="abs", unmix_kw=dict(pev=True, misfit=True, choose="width",
                                                                              per_pair=True)),
              # 2026-11-03: + per-type guard (unmixed effect outside the calibrated interval -> calibrated)
              "auto_wg": dict(estimator="auto", sim_widen="abs", unmix_kw=dict(pev=True, misfit=True, choose="width_guard")),
              # freeze v2 (2026-11-03): program_deconvolution defaults = auto_wg
              "auto_v2": dict(estimator="auto"),
              # freeze v4 (2026-11-09): freeze v2 with groups = donors, the v2 arm inside v4g_pair (secondary reference)
              "auto_v2_pair": dict(estimator="auto", paired=True),
              # development 2026-11-11 (docs/improvement_research_2026-11.md): freeze v2 unchanged, intermediate
              # parts of both routes saved to <ds>__s<k>__auto_v2_parts.npz for offline variants
              "auto_v2_parts": dict(estimator="auto", unmix_kw=dict(keep_parts=True)),
              # as auto_v2_parts plus the design check's per-cohort simulation errors (v5_bias_offline.py)
              "auto_v2_sims": dict(estimator="auto", unmix_kw=dict(keep_parts=True)),
              # plan E6c (2026-11-12): calibrated route reports the size-matched simulated error; routing as v2
              "auto_v5s": dict(estimator="auto", sim_widen="sized"),
              # freeze v5 (2026-11-16, method_spec "Method freeze v5"): the package entry point, = auto_v5s
              "v5": dict(estimator="v5"),
              # 2026-11-25 (PTB MDR vs DS null, user asked for a lower standard): freeze v5 at interval level 0.80 /
              # 0.67 instead of 0.90; post-hoc sensitivity analysis on already used held-out splits, not a new freeze
              "v5_l80": dict(estimator="v5", level=0.80),
              "v5_l67": dict(estimator="v5", level=0.67),
              # 2026-12-01 post-hoc check: v5 on PALM-lite fractions where the stored joint NB fits did not converge
              "v5_lite": dict(estimator="v5", lite=True),
              # the reported form (rows assembled from v5_lite / lite-fraction v5 rows; rerunning gives the same)
              "v5f": dict(estimator="v5", lite=True),
              # plan W2 / E7 (2026-11-12): Student-t deviation prior (nu = 1, Cauchy; nu = 4), routing as v2
              "auto_v5t1": dict(estimator="auto", unmix_kw=dict(robust_nu=1.0)),
              "auto_v5t4": dict(estimator="auto", unmix_kw=dict(robust_nu=4.0)),
              # plan E22 (2026-11-12): sized + unmixed route widened to the simulated unmixed error, with simulated
              # responses that are not exactly beta G (per-type weight jitter weight_sd); u0 = widening only (control)
              "auto_v5u0": dict(estimator="auto", sim_widen="sized", unmix_kw=dict(unmix_widen=True)),
              "auto_v5u05": dict(estimator="auto", sim_widen="sized", unmix_kw=dict(unmix_widen=True, weight_sd=0.5)),
              "auto_v5u10": dict(estimator="auto", sim_widen="sized", unmix_kw=dict(unmix_widen=True, weight_sd=1.0)),
              # plan E23 (2026-11-12): freeze v2 with the design check's cohorts simulated with realistic responses
              # (per-type weight jitter), parts and per-cohort errors saved (npz) for offline exposure-based widening
              "auto_v5j05_sims": dict(estimator="auto", n_sim=20, unmix_kw=dict(keep_parts=True, weight_sd=0.5)),
              "auto_v5j10_sims": dict(estimator="auto", n_sim=20, unmix_kw=dict(keep_parts=True, weight_sd=1.0)),
              # v3 development (2026-11-04, docs/v3_plan.md item 9): pool the types to the shared-response fit where
              # their deviations are not distinguishable (Wald test, alpha 0.1); else as auto_v2
              "auto_v3pool": dict(estimator="auto", unmix_kw=dict(pool=True)),
              "auto_v3partial": dict(estimator="auto", unmix_kw=dict(pool="partial")),
              "direct": dict(estimator="direct", direct_kw=dict(n_boot=40)),
              "direct_nb": dict(estimator="direct", direct_kw=dict(n_boot=40, weights="nb")),
              "direct_pair": dict(estimator="direct", paired=True, direct_kw=dict(n_boot=40)),
              # v4 development (2026-11-05, docs/v4_plan.md sections 4-7): GLS unmixing, off-program and
              # fraction-error calibration (core.gls); assembled bulk: frac_sd 0; paired designs: v4_pair
              "v4": dict(estimator="v4"),
              "v4_pair": dict(estimator="v4", paired=True),
              # + shrunk type deviations (calibrated as shrunk) and the study-vs-simulation noise ratio
              "v4s": dict(estimator="v4", v4_kw=dict(shrink=True, noise_anchor=True)),
              "v4s_pair": dict(estimator="v4", paired=True, v4_kw=dict(shrink=True, noise_anchor=True)),
              # stacked: simulation-fitted combination of GLS and the reallocated contrast per (type, program)
              "v4k": dict(estimator="v4", v4_kw=dict(stack=True, noise_anchor=True)),
              "v4k_pair": dict(estimator="v4", paired=True, v4_kw=dict(stack=True, noise_anchor=True)),
              # + noise ratio on the within-arm noise of the reallocated activity (shared by both estimators)
              "v4k2": dict(estimator="v4", v4_kw=dict(stack=True, noise_anchor=True, raw_noise=True)),
              "v4k2_pair": dict(estimator="v4", paired=True, v4_kw=dict(stack=True, noise_anchor=True, raw_noise=True)),
              # + tree-structured shrinkage (myeloid / lymphoid) as a third stacked estimator (modelling review)
              "v4kt": dict(estimator="v4", v4_kw=dict(stack=True, noise_anchor=True, tree=True)),
              "v4kt_pair": dict(estimator="v4", paired=True, v4_kw=dict(stack=True, noise_anchor=True, tree=True)),
              # overnight 2026-11-05: noise-matched simulated cohorts (no interval scaling) and a ridge-GLS third
              # stacked estimator (60 cohorts)
              "v4kn": dict(estimator="v4", v4_kw=dict(stack=True, noise_match=True)),
              "v4kn_pair": dict(estimator="v4", paired=True, v4_kw=dict(stack=True, noise_match=True)),
              "v4kr": dict(estimator="v4", v4_kw=dict(stack=True, noise_anchor=True, ridge_stack=True, n_sim=60)),
              "v4kr_pair": dict(estimator="v4", paired=True, v4_kw=dict(stack=True, noise_anchor=True, ridge_stack=True,
                                                                        n_sim=60)),
              "v4knr": dict(estimator="v4", v4_kw=dict(stack=True, noise_match=True, ridge_stack=True, n_sim=60)),
              "v4knr_pair": dict(estimator="v4", paired=True, v4_kw=dict(stack=True, noise_match=True, ridge_stack=True,
                                                                         n_sim=60)),
              # 2026-11-06 (docs/v4_plan.md section 12): v4 stacked where core.gls.gate_statistics passes, else v2
              "v4g": dict(estimator="v4gated"),
              "v4g_pair": dict(estimator="v4gated", paired=True)}

# the defaults changed at freeze v2 (sim_widen "abs", choose "width_guard"): every older estimator keeps the
# settings it was run with (freeze v1 defaults sim_widen=True, choose="rmse")
for _n, _kw in ESTIMATORS.items():
    if _kw.get("estimator") in ("auto", "unmix") and not _n.startswith(("auto_v2", "auto_v3", "auto_v5")):
        _kw.setdefault("sim_widen", True)
        _kw["unmix_kw"] = {"choose": "rmse", **_kw.get("unmix_kw", {})}


def _setup(dsn, split):
    import program2cell as pb
    ds = db.DATASETS[dsn]
    table = db._table(ds)
    prog = db._programs(pb, "progeny7")
    b = db._benchmark(table, ds, split)
    inp = pb.prepare_inputs(b.bulk, b.reference, prog, treatment=b.treatment, max_genes=1000)
    T = np.asarray(inp.T)
    truth = b.truth(inp)
    beta = pb.core.contrast(T)(truth["delta"])
    z7 = os.path.join(ROOT, "benchmarks", "dev", dsn, "s%d__joint_nb.npz" % split)
    if os.path.exists(z7):
        z = np.load(z7)["pi"]
        src = dict(fraction_draws=z[np.linspace(0, len(z) - 1, 50).astype(int)])
        fsrc = "palm"
    else:
        src, fsrc = dict(engine="lite"), "lite"
    cal = pb.calibration_from_table(table, set(b.meta["donor_id"].astype(str)), inp.cell_types, inp.genes, inp.Gmat,
                                    ref_filter=ds.get("ref_filter"),
                                    all_specimens=ds.get("all_test_specimens", False), seed=split)
    donors = b.meta["donor_id"].astype(str).values
    return pb, inp, T, beta, truth, src, fsrc, cal, donors


def score(effects, lo, hi, calls, beta, cell_types, programs, known):
    from program2cell.compare import known_answer as ka
    s = dict(cov=float(((beta >= lo) & (beta <= hi)).mean()),
             r=float(np.corrcoef(effects.ravel(), beta.ravel())[0, 1]),
             rmse=float(np.sqrt(((effects - beta) ** 2).mean())), width=float((hi - lo).mean()),
             r_t=float(np.corrcoef(effects.ravel(), beta.ravel())[0, 1]) if np.abs(beta).max() >= R_MIN_EFFECT
             else np.nan,
             calls=int(calls.sum()),
             # calls on pairs whose true effect is essentially zero (all programs): the truth-based false
             # positive rate (the label-based fpr below counts weak real responders, e.g. BICR31 +0.12 p53)
             fpr_null=float(calls[np.abs(beta) < 0.05].mean()) if (np.abs(beta) < 0.05).any() else np.nan)
    if known is not None and known["program"] in programs:
        j = programs.index(known["program"])
        resp = np.array([known["types"] is None or c in known["types"] for c in cell_types])
        e, c = effects[:, j], calls[:, j]
        s["auroc"] = ka.responder_auroc(e, resp, known["sign"]) if (~resp).any() else np.nan
        s["tpr"] = float((c & (np.sign(e) == known["sign"]))[resp].mean())
        s["fpr"] = float(c[~resp].mean()) if (~resp).any() else np.nan
        # truth-based: known-program pairs with a clear true effect (|beta| >= 0.1) called with the right sign
        # (label-based tpr counts e.g. LNCaP under trametinib, true MAPK -0.04: a non-responder in fact)
        clear = np.abs(beta[:, j]) >= R_MIN_EFFECT
        s["tpr_t"] = float((c & (np.sign(e) == np.sign(beta[:, j])))[clear].mean()) if clear.any() else np.nan
        s["cov_known"] = float(((beta[:, j] >= lo[:, j]) & (beta[:, j] <= hi[:, j])).mean())
    return s


def run(datasets, splits, names):
    os.makedirs(OUT, exist_ok=True)
    for dsn in datasets:
        for split in splits:
            todo = [n for n in names if not os.path.exists(os.path.join(OUT, "%s__s%d__%s.json" % (dsn, split, n)))]
            if not todo:
                continue
            pb, inp, T, beta, truth, src, fsrc, cal, donors = _setup(dsn, split)
            if not ((T == 1).any() and (T == 0).any()):
                # e.g. parse_il10: only Donor4 has IL-10 samples, so a split whose test donors exclude it has no
                # treated arm; not evaluable, skipped (no json), reported as such
                print("[%s] %s s%d SKIPPED: no %s samples" % (time.strftime("%H:%M"), dsn, split,
                                                           "treated" if not (T == 1).any() else "control"), flush=True)
                continue
            for name in todo:
                kw = dict(ESTIMATORS[name])
                if kw.pop("paired", False):
                    kw["groups"] = donors
                src_, fsrc_ = (dict(engine="lite"), "lite") if kw.pop("lite", False) else (src, fsrc)
                t0 = time.time()
                r = pb.program_deconvolution(inp, cal, seed=split, **src_, **kw)
                lo, hi = r.effects_interval
                s = score(r.effects, lo, hi, r.calls, beta, list(inp.cell_types), list(inp.programs), KNOWN.get(dsn))
                s.update(dataset=dsn, split=split, estimator=name, fractions=fsrc_, seconds=time.time() - t0,
                         unmixed=",".join(r.info.get("unmix", {}).get("programs", [])),
                         pooled=",".join(r.info.get("unmix", {}).get("pooled", [])),
                         guard=r.info.get("unmix", {}).get("guard"), condition=r.info.get("unmix", {}).get("condition"),
                         p_het=r.info.get("unmix", {}).get("p_heterogeneity"),
                         gate=r.info.get("gate"),
                         arrays=dict(effects=r.effects.tolist(), lo=lo.tolist(), hi=hi.tolist(),
                                     calls=r.calls.tolist(), beta=beta.tolist(), cell_types=list(inp.cell_types),
                                     programs=list(inp.programs)))
                parts = r.info.get("parts")
                if parts is not None:
                    np.savez_compressed(os.path.join(OUT, "%s__s%d__%s.npz" % (dsn, split, name)),
                                        **{k: np.asarray(v, float) for k, v in parts.items() if v is not None},
                                        beta=beta, T=T, fractions=np.asarray(r.fractions, float))
                    r.info.pop("parts")
                with open(os.path.join(OUT, "%s__s%d__%s.json" % (dsn, split, name)), "w") as fh:
                    json.dump(s, fh, default=float)
                print("[%s] %s s%d %-9s cov %.2f r %.3f %s(%.0fs)" % (
                    time.strftime("%H:%M"), dsn, split, name, s["cov"], s["r"],
                    "auroc %.2f tpr %.2f fpr %.2f " % (s.get("auroc", np.nan), s.get("tpr", np.nan),
                                                       s.get("fpr", np.nan)) if "tpr" in s else "", s["seconds"]),
                      flush=True)


def _split_set(df, heldout):
    """Development splits (< 10), held-out v1 (10-19; heldout=True), held-out v2 (20-29; heldout="v2") or held-out
    v4 (40-49; heldout="v4") or held-out v5 (30-39; heldout="v5"). Splits 20-29 were v4/v5 development after the
    v2 held-out run."""
    if heldout == "v5":
        return df[(df.split >= 30) & (df.split < 40)]
    if heldout == "v2":
        return df[(df.split >= 20) & (df.split < 30)]
    if heldout == "v4":
        return df[(df.split >= 40) & (df.split < 50)]
    return df[(df.split >= db.HELDOUT_FROM) & (df.split < 20)] if heldout else df[df.split < db.HELDOUT_FROM]


def summary(heldout=False):
    """Development splits (< db.HELDOUT_FROM) or, with heldout=True, the held-out splits only."""
    rows = []
    for f in sorted(glob.glob(os.path.join(OUT, "*.json"))):
        s = json.load(open(f))
        a = s.pop("arrays", None)
        if a is not None:                                          # rescore with the current metrics
            s.update(score(*(np.asarray(a[k], float) for k in ("effects", "lo", "hi")), np.asarray(a["calls"], bool),
                           np.asarray(a["beta"], float), a["cell_types"], a["programs"], KNOWN.get(s["dataset"])))
        rows.append(s)
    df = pd.DataFrame(rows)
    df = _split_set(df, heldout)
    print("== %s splits: %s" % ({True: "held-out v1", "v2": "held-out v2", "v4": "held-out v4"}.get(heldout, "development"), sorted(df.split.unique())))
    cols = [c for c in ("cov", "r", "r_t", "rmse", "width", "calls", "fpr_null", "auroc", "tpr", "tpr_t", "fpr", "cov_known")
            if c in df]
    t = df.groupby(["dataset", "estimator"], sort=False)[cols].mean()
    t.insert(0, "n", df.groupby(["dataset", "estimator"], sort=False).split.nunique())
    ok = pd.Series(True, index=t.index)
    for m, (op, v) in TARGETS.items():
        m = "r_t" if m == "r" else m
        if m in t:
            good = (t[m] >= v) if op == ">=" else (t[m] <= v)
            ok &= good | t[m].isna()
    t["PASS"] = np.where(ok, "yes", "-")
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    print(t.round(3).to_string())
    print("\ntargets:", ", ".join("%s %s %s" % (m, op, v) for m, (op, v) in TARGETS.items()))


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(heldout={"heldout": True, "heldout2": "v2", "heldout4": "v4", "heldout5": "v5"}.get(sys.argv[2], False) if len(sys.argv) > 2 else False)
    else:
        names = sys.argv[4].split(",") if len(sys.argv) > 4 else list(ESTIMATORS)
        run(sys.argv[2].split(","), db._splits(sys.argv[3]), names)
