# PALM method specification (frozen core, 2026-10-27)

*The method as it will be written up in the paper. It records what is fixed, what each step does, its
defaults, and the evidence behind each choice. Open items O1–O5 were settled by the 2026-10-27 overnight
run (section 7). The second round (section 7b, 2026-10-28) adds:
- the leakage-aware effect width;
- proxy calibration for PALM;
- Kang IFN-β validation;
- CIBERSORT;
- a fix to `estimate_delta`.

Its results are pending. For the plain-language explanation see `palm_method_explained.md`. For metrics and results
see `benchmarking.md`.*

---

## Method freeze v5 (2026-11-16; git tag `method-freeze-v5`)

User decision 2026-11-16: confirm the v5 candidate on the reserved held-out splits 30–39 before writing Paper 1
Results. Evidence: `docs/weak_points_plan_2026-11-12.md` §4b (E6 `sized_fx`).

**What changed from v2:** only the reported calibrated interval. Estimates, routes (unmixed vs calibrated), the
guard and the unmixed intervals are those of freeze v2.

| Step | v2 | v5 |
|---|---|---|
| Fractions, activity, calibration, routing, guard | as v2 | unchanged |
| Calibrated-route interval | max(conformal, √(q_abs² + (t·se_r)²)), q_abs = 90% quantile of the absolute simulated leakage error over all design-check cohorts | the same with q_abs from the design-check cohorts whose largest planted \|β\| per program is ≤ the study's largest calibrated \|effect\| for that program (at least the 3 smallest cohorts); `sim_widen="sized"` |
| Package default | `estimator="auto"` (v4gated from 2026-11-09, failed) | `estimator="v5"` |

`estimator="auto"` remains available and reproduces freeze v2. Opt-in strict calls (`calls="bh"`) are not part of
the freeze.

**Checks made before the freeze (development splits 20–29 only):**
- Offline (`v5_sims_offline.py`, 130 runs): power 0.269 → 0.316 (+0.047 [+0.017, +0.081]), null calls +0.002
  [+0.001, +0.005], coverage 0.982 → 0.970 (worst dataset 0.91), every dataset passes S1. Package `estimator="v5"`
  reproduces the offline values to 1e-10 (Kang and McFarland split 20).
- Further improvements tried and not adopted (2026-11-16, offline, no new fits):
  - matching on the *true* effect size instead of the estimated one gives the same quantile (Kang 0.194 vs
    0.196; McFarland idasanutlin 0.100 vs 0.111), so size matching is at its ceiling;
  - pattern matching (keep cohorts as heterogeneous as the study): real worst-type relative errors (0.85–1.21)
    match the simulated mixed patterns (≈ 1.1), and the estimated heterogeneity is biased low (McFarland 0.30
    vs true 0.40), so it would under-cover;
  - paired designs (`groups` = donors on Kang and Zhang): on held-out 40–49 paired v2 had lower Kang power
    (0.143 vs 0.263) and wider intervals.

**Held-out protocol (fixed before any split 30–39 result exists):**
- **Splits:** 30–39 of every dataset; never run (no output files exist for them on 2026-11-16). Splits 20–29
  were v4 and v5 development; 40–49 were the v4 held-out run.
- **Datasets:** the 13 datasets of freeze v2 (`scripts/experiments/heldout_v5_chain.sh`, lanes a–d): PALM
  fractions (joint NB fit on McFarland, Kang and Zhang; PALM-lite elsewhere), CIBERSORT and InstaPrism for
  `practice_vs_palm.py`. TOAST, TCA and cellGeometry are not rerun (compared on held-out 20–29 and 40–49).
  COMBAT sepsis vs healthy: `combat_v5.py` (single-cell, raw, offset-corrected and self-offset bulk; v2 and v5).
- **PALM effects:** `v5` and `auto_v2` on the same splits (unpaired on Kang and Zhang, as in freeze v2);
  `diff` as a reference.
- **Pre-registered decision rule** (`scripts/experiments/heldout_v5_compare.py`, committed with this tag):
  - Scores per dataset × split (`fraction_error.score`); differences v5 − v2; means over splits, then over the
    13 datasets with equal weight; 95% two-stage cluster bootstrap CI (datasets, then splits), 4000 draws, seed 0.
  - C0: v5 and v2 effects identical on every run (max |difference| ≤ 1e-8); otherwise a deviation, no decision.
  - S1: on every dataset, v5 coverage ≥ 0.85 and null-call rate ≤ 0.10.
  - S2: coverage difference lower CI ≥ −0.03 and null-call difference upper CI ≤ +0.02.
  - S3: on COMBAT raw and offset-corrected bulk, v5 makes no more than 0.2 wrong-sign calls per split beyond v2.
  - E (primary): mean difference in power (calls with the right sign among \|β\| ≥ 0.1). "Superior" if the lower
    CI > 0; otherwise "not shown". No non-inferiority claim: with equal estimates, v5 is adopted only for more
    power. Development value +0.047 [+0.017, +0.081] (chosen on those splits, so optimistic).
  - Outcome: C0 and S1–S3 pass and E superior → v5 is the Paper 1 method. Otherwise freeze v2 stays the Paper 1
    method, the package default is set back to `auto`, and v5 is reported as secondary.
  - Secondary, no decision: width, r and within-program r (equal by construction), cell lines vs PBMC,
    study-level power difference with an exact sign-flip p over the 5 studies (descriptive; the dataset-level CI
    is optimistic because datasets share donors within a study).
  - Transport (descriptive, lane e): 9 perturbations never used in v5 development (Parse IFN-α, IL-10, IL-1β,
    IL-6; Tahoe afatinib, alpelisib, bortezomib, everolimus, paclitaxel), splits 30–39, `v5` and `auto_v2`;
    `heldout_v5_compare.py transport`.
  - Multiplicity: one primary endpoint, tested once on splits 30–39.
- **Reporting:** `heldout_v5_compare.py`, `causal_loop.py summary heldout5`, `practice_vs_palm.py summary
  heldout5` (PALM_EST=v5), `combat_v5.py summary 30-39`; every dataset and metric, pass or fail; results in
  `docs/heldout_v5_results.md`; nothing is rerun or retuned after results are seen.
- **Result (2026-11-17, `benchmarks/dev/heldout_v5_decision.txt`): v5 is the Paper 1 method and stays the package
  default.** C0 pass (max |v5 − v2| = 0); S1 pass (lowest dataset coverage 0.897, highest null-call rate 0.074);
  S2 pass (coverage difference lower CI −0.016, null-call difference upper CI +0.008); S3 pass (wrong-sign calls
  per split 0.3 vs 0.1 real, 0.1 vs 0.0 real_offset); E superior, power +0.047 [+0.010, +0.097]. Secondary: PBMC
  +0.084 [+0.024, +0.163], cell lines +0.004 [0.000, +0.013]; study-level sign-flip p 0.125 (3 of 5 studies
  nonzero). Transport (9 datasets): power +0.036 [0.000, +0.106], coverage −0.011, null calls +0.002. Deviation:
  an interim look at lanes a, b, e and part of c, d on 2026-11-17 08:50
  (`benchmarks/dev/heldout_v5_interim_20261117_0850.txt`); the rule and code were not changed after it.

## Method freeze v4 (2026-11-09; git tag `method-freeze-v4`)

**There is no v3 freeze.** The user decided on 2026-11-09 to drop the planned v3 (correctness and scoring) freeze
and freeze gated v4 directly. The v3 additions stay in the package as opt-in reporting and are not part of
what this freeze claims: self-tests, the F6 missing-type score, μ and shared-vs-restricted output, and the
real-bulk scoring rules. Splits 30–39 stay unused, in reserve. Evidence: docs/v4_plan.md sections 8–13.

**What changed from v2:** only the default effect estimator.

| Step | v2 | v4 |
|---|---|---|
| Fractions, activity, calibration | as v2 | unchanged |
| Effects | `estimator="auto"` (width_guard route) | `estimator="v4gated"`. It runs `auto` (freeze v2, unchanged) and `v4` (GLS unmixing stacked with the reallocated contrast per (type, program), with simulation-fitted weights and the study-vs-simulation noise ratio). It returns v4 where `core.gls.gate_statistics` passes: heterogeneity (median over programs of Q_p / (C − 1)) ≥ 0.2 **and** agreement (r between the v4 and v2 effect tables) ≥ 0.4. Otherwise it returns v2. |
| Fraction noise in v4's calibration | — | 0 for assembled bulk with PALM-lite fractions; `FRAC_SD_REAL_BULK` (raw 1.0, platform-corrected 0.8) for real bulk; external fractions: estimate floored at 0.35 |
| Paired designs | `groups` not used by `auto_v2` on Kang and Zhang | `groups` = donors on Kang and Zhang (`v4g_pair`), passed to both arms of the gate |

`estimator="auto"` remains available and reproduces freeze v2.

**Held-out protocol (fixed before any v4 held-out number exists):**
- **Splits:** 40–49 of every dataset. They have never been run. Splits 20–29 were v4 development, and 30–39
  are unused.
- **Datasets and comparators:** as freeze v2 (`scripts/experiments/heldout_v4_chain.sh`, lanes a–d: the same
  13 datasets, PALM fractions, CIBERSORT, InstaPrism, TOAST, TCA and cellGeometry where affordable, PALM's module
  on comparator fractions). COMBAT sepsis vs healthy uses `combat_v4.py`: single-cell, raw, offset-corrected and
  self-offset bulk; v2, v4k and gated v4.
- **PALM effects:** gated v4 (`v4g`; `v4g_pair` on Kang and Zhang) **and** freeze v2 (`auto_v2`) on the same
  splits, so the comparison is out of sample for both. `diff` is kept as a reference.
- **Pre-registered decision rule** (`scripts/experiments/heldout_v4_compare.py`, committed with this tag):
  - Scores: coverage, r, within-program r, null-call rate, power and width per dataset × split. Differences
    are gated v4 − v2. Means are taken over splits, then over the 13 datasets with equal weight. CIs are 95%
    two-stage cluster bootstrap (datasets, then splits within each), 4000 draws, seed 0.
  - S1: on every dataset, gated v4 has coverage ≥ 0.85 and null-call rate ≤ 0.10.
  - S2: the coverage difference has lower CI ≥ −0.03, and the null-call difference has upper CI ≤ +0.02.
  - S3: on COMBAT raw and offset-corrected bulk, gated v4 makes no more than 0.2 wrong-sign calls per split
    beyond v2.
  - E (primary): mean difference in r. "Superior" if the lower CI > 0. "Non-inferior" if the mean > 0 and the
    lower CI > −0.03. Otherwise "not shown". The development value (splits 20–29, chosen on them) was +0.036.
  - Outcome: if S1–S3 pass and E is superior or non-inferior, gated v4 is the Paper 1 method, with the claim
    worded by E. Otherwise freeze v2 stays the Paper 1 method and gated v4 is reported as secondary.
  - Secondary, reported with no decision attached: within-program r, power and width; cell lines vs PBMC; gate
    choices per dataset against development (v4 expected on McFarland and Tahoe, never on Parse or Zhang);
    on Kang and Zhang, paired freeze v2 (`auto_v2_pair`, the v2 arm inside `v4g_pair`). This separates the
    effect of pairing from v4. On development splits 20–29, `v4g_pair` (paired v2 arm) gave r 0.91 on Kang,
    against 0.83 for the offline gate with the unpaired v2 arm. On Zhang it gave 0.82 vs 0.84, with null calls
    0.012 vs 0.004. The choices were the same on all 20 splits, so the difference is the paired v2 arm.
  - Multiplicity: one primary endpoint, tested once on splits 40–49. The v2 held-out splits (20–29) were not
    reused as test data.
- **Reporting:**
  - `heldout_v4_compare.py`, `causal_loop.py summary heldout4`, `practice_vs_palm.py summary heldout4` (with
    PALM_EST=v4g) and `combat_v4.py summary 40-49`;
  - every dataset and every metric, pass or fail;
  - nothing is rerun or retuned after the results are seen.
- **Amendment (2026-11-09, after the tag and lane launch, before any split 40–49 result existed; commit after
  `method-freeze-v4`).** It follows a methods review of the protocol. The method and the S1–S3 criteria are
  unchanged.
  1. *Non-inferiority margin anchored:* 0.02 was not justified. The new margin is 0.03: half the pooled
     within-dataset SD of the per-split r difference on development splits 20–29 (0.5 × 0.055 = 0.027,
     rounded). A loss smaller than half of one split's typical fluctuation counts as negligible. This loosens
     the margin.
  2. *Study-level sensitivity (descriptive):* the 13 datasets come from 5 studies, and datasets within a study
     share donors and references, so the dataset-level CI is optimistic. Reported: the mean difference per
     study, the study-weighted mean, and an exact one-sided sign-flip p over the 5 studies. On development
     splits the differences were Kang +0.015, Zhang 0, McFarland −0.031, Tahoe +0.128 and Parse 0. Two
     studies at exactly 0 cannot contribute, so the smallest attainable p is 1/8. This analysis cannot reach
     significance by construction and is reported to show that the gain depends on Tahoe.
  3. *Transport check (descriptive, no decision; lane e):* 9 perturbations never run in development: Parse
     IFN-α, IL-10, IL-1β and IL-6, and Tahoe afatinib, alpelisib, bortezomib, everolimus and paclitaxel, on
     splits 40–49 with `v4g` and `auto_v2`. These are new perturbations of two benchmark studies, not new
     studies. No unused independent study is available, so transport to a new laboratory, platform or tissue
     stays untested.
- **Result (2026-11-10, `docs/heldout_v4_results.md`):** S1 FAIL (gated v4 null calls 0.121 on McFarland
  idasanutlin, 0.107 on trametinib), S2 FAIL (null-call difference upper CI +0.027), S3 pass, E non-inferior
  (r +0.030 [−0.012, +0.081]). **Outcome: freeze v2 (`estimator="auto"`) stays the Paper 1 method; gated v4 is
  reported as secondary.** The package default (`v4gated`) was replaced at freeze v5 (2026-11-16) by `v5`;
  it returns to `auto` if v5 fails its held-out rule.

## Method freeze v2 (2026-11-03; git tag `method-freeze-v2`)

**What changed from v1:** one change to how `estimator="auto"` picks the route per program, plus the
interval allowance that v1 had as an option. Evidence: section 4.8.

| Step | v1 | v2 |
|---|---|---|
| Fractions, activity, calibration | as v1 | unchanged |
| Calibrated programs' interval | `sim_widen=True` (studentised) | `sim_widen="abs"` (absolute leakage error per type + study noise) |
| Unmix or calibrate, per program | lower simulated RMSE | narrower simulation-calibrated interval, with a per-type guard: a type whose unmixed effect falls outside its calibrated interval keeps the calibrated result (`UNMIX_DEFAULTS["choose"] = "width_guard"`) |
| Real bulk with a single-cell reference | — | `correct_platform(bulk, ref)` before `prepare_inputs` (opt-in step; COMBAT) |

**Held-out protocol (fixed before any v2 held-out number exists):**
- **Splits:** 20–29 of every dataset. They have never been run. Splits 10–12 were used by v1 and are not reused.
- **Datasets** (`scripts/experiments/heldout_v2_chain.sh`, lanes a–d):
  - McFarland idasanutlin and trametinib; Kang IFN-β; Zhang; Tahoe RMC-6236, encorafenib, trametinib and
    gemcitabine; Parse IFN-γ, IFN-β, GM-CSF, IL-4 and TNF-α;
  - COMBAT real bulk (sepsis and severe COVID; raw, paired-offset and study-offset bulk, and single-cell bulk).
- **PALM:**
  - fractions from the full NB fit where it is affordable (McFarland, Kang, Zhang), else PALM-lite;
  - effects from `program_deconvolution` defaults (`causal_loop` estimator `auto_v2`); `diff` as reference.
- **Comparators:**
  - CIBERSORT, InstaPrism, NNLS reallocation and a naive bulk score, each followed by the usual t-test;
  - TOAST, TCA and cellGeometry where affordable (McFarland, Kang, Zhang);
  - PALM's module on each comparator's fractions;
  - InstaPrism + t-test on COMBAT.
- **Calling rules:** p < 0.1 and BH q < 0.1 for comparators; PALM's interval for PALM.
- **Metrics and targets:** as v1 (coverage ≥ 0.85; r ≥ 0.9 where max |β| ≥ 0.1; calls on null pairs ≤ 0.1;
  AUROC ≥ 0.95; truth-based TPR ≥ 0.9).
- **Reporting:**
  - every dataset and every metric, pass or fail;
  - paired PALM − comparator differences with bootstrap CIs over dataset × split
    (`practice_vs_palm.py summary heldout2`);
  - `causal_loop.py summary heldout2` and `combat_real.py summary`;
  - nothing is rerun or retuned after the results are seen.
- **Result (run 2026-11-03/04, once): docs/heldout_v2_results.md.**
  - Coverage (0.93–1.00) and false calls on unchanged pairs (≤ 0.08) met the targets on all 13 datasets and
    on COMBAT real bulk (false calls 0.000–0.006).
  - All five targets met on 5 of 13 (McFarland idasanutlin and trametinib; Parse IFN-β, IFN-γ, TNF-α). Missed:
    r ≥ 0.9 on 8 (Kang 0.82, Zhang 0.85, Parse GM-CSF 0.85 and IL-4 0.69, Tahoe 0.42–0.81); true effects called
    on Kang (0.40) and Tahoe RMC-6236 / encorafenib / gemcitabine (0.78 / 0.40 / 0.00).
  - Against deconvolution + t-test: coverage +0.55, false calls −0.50, true effects called −0.33, r not
    different (paired CIs over 130 dataset × splits).
  - No change follows under v2; changes are v3 (docs/v3_plan.md) with new held-out splits 30–39.

## Method freeze v1 (2026-10-29; git tag `method-freeze-v1`)

> **Freeze lifted 2026-10-30** for further development. Splits 10–12 have been used, so they are no longer
> held out. A new freeze needs a new tag (`method-freeze-v2`) and fresh held-out splits (e.g. 20–22).
> Development continues on splits 0–9 only. The v1 results below stay as the record of that freeze.
> Superseded by freeze v2 (above). Post-freeze work: InstaPrism replaces BayesPrism as the competitor; opt-in `plant="observed"` design check
> (not adopted); opt-in shared-response output (`unmix_kw=dict(shared=True)`, `shared_response`).

**What is frozen** (the method reported in Paper 1):

| Step | Setting |
|---|---|
| Fractions | full PALM, `run_palm_fast(likelihood="nb", activity="common", use_m=False)`, 50 posterior draws (PALM-lite or external fractions in module mode) |
| Activity | posterior reallocation + `estimate_delta`; calibration on reference donors (`calibration_from_table`, 5 donor folds), `effect_interval="lk"`, level 0.9 |
| Effects | `program_deconvolution` defaults: `estimator="auto"`, `UNMIX_DEFAULTS = dict(pev=True, misfit=True)`, `sim_widen=True`, `n_sim=10`; `covariates` / `groups` when the design has them |
| Targets | coverage ≥ 0.85, r ≥ 0.9 (where max \|β\| ≥ 0.1), calls on null pairs ≤ 0.1, responder AUROC ≥ 0.95, truth-based TPR ≥ 0.9 |

**Rules after the freeze:**
- Defaults and the code paths they use do not change. A bug fix that changes results is recorded here, with
  old and new numbers.
- New engines or options are opt-in only and reported as post-freeze.
- **Held-out splits 10–12** of every dataset are run once with the frozen setting, and their numbers are the
  ones the paper reports. Splits 0–9 stay for development. The runner is
  `scripts/experiments/heldout_chain.sh`. Its rows are the s10–s12 files in the usual directories, and the
  summaries (`causal_loop.py summary heldout`, `practice_vs_palm.py summary heldout`) go to
  `benchmarks/dev/heldout_summary.txt`. Development summaries exclude splits ≥ 10.
- Competitor and current-practice comparisons (C1/C2, `scripts/experiments/practice_vs_palm.py`) use the
  same held-out splits.

**Known limits, reported and not fixed:**
- Minor cell types with little spread in composition (Kang B/NK) get no calls: their effects can't be
  identified from the bulk.
- Coverage when the response varies between patients is untested; this is for the disease arm.

**Held-out results (run once, finished 2026-10-29 20:31; `benchmarks/dev/heldout_summary.txt`):**

| Dataset | Coverage | r | False calls (null pairs) | Known answer | CIBERSORT + t-test false calls |
|---|---|---|---|---|---|
| McFarland idasanutlin | 0.92 | 0.92 | 0.014 | AUROC 1.0, responders found 0.75 | 0.78 |
| McFarland trametinib | 0.93 | 0.87 | 0.000 | responders found 1.0 | 0.77 |
| Zhang | 0.98 | — | 0.000 | — | 0.00 |
| Kang | 1.00 | 0.94 | 0.000 | responders found 0 (power) | 0.69 |

Paired over the 12 dataset × split units, PALM minus CIBERSORT + t-test (BH):
- coverage +0.54 [0.34, 0.72];
- false calls −0.56 [−0.72, −0.36];
- responders found −0.42 [−0.72, −0.14].

PALM finds fewer responders than the t-test because the t-test calls nearly everything.

Two targets missed on held-out:
- trametinib r is 0.87, against a target of 0.9;
- idasanutlin responders found is 0.75, against a target of 0.9 (0.92 on development).

These are reported as they are.

---

## 0. Summary

PALM deconvolves gene-program activity per cell type from bulk RNA-seq in three steps:

1. **Fractions.** Estimate cell-type read fractions π, with uncertainty, from one of three engines:
   - full PALM (Bayesian), the accurate option;
   - PALM-lite (multinomial EM), the fast option;
   - any external method, used as a module.
2. **Activity.** Split each bulk sample's reads between cell types in proportion to π × B ("posterior
   reallocation"). Then estimate each type's program shift δ against its reference profile.
3. **Calibration and effects.**
   - Map δ̂ to the truth scale with a regression learned on reference donors.
   - Give conformal intervals for activity.
   - Estimate treatment effects β per cell type and program, with intervals that account for fraction,
     calibration and residual uncertainty.

What is *not* in the method: the joint model's own δ estimate is not the reported activity. Reallocation on
its fractions beats it on the δ truth (section 6).

---

## 1. Inputs

| Symbol | Shape | Meaning |
|---|---|---|
| Y | N × G | Bulk counts, after gene selection |
| B | C × G | Reference profiles: per cell type, the mean over reference donors of per-donor pseudobulk shares (rows sum to 1) |
| G | P × G | Program weights from the prior set |
| T | N | Treatment / contrast indicator (optional; covariates X optional) |
| Reference donors | — | Single-cell or per-donor pseudobulk counts. Used for B and for the calibration set (section 4). They must not overlap the bulk donors. |

**Gene selection:** Fisher (Bayesian D-optimal) selection, `select_genes(method="fisher")`, with
`max_genes=1000` in the benchmark.

**Program prior sets:**
- **Fitting:** PROGENy top-500, 7 pathways, used only to fit fractions.
- **Reallocation:** any prior set; the user chooses. Benchmarked: PROGENy-7, PROGENy-14 (top-200),
  CollecTRI immune TFs (26) and Hallmark immune (15).
- Fitting once and reallocating under another set matches a native fit at about 1/15 of the cost
  (section 7, O1).

---

## 2. Step 1: fractions

All engines return read fractions π (N × C) on the modelled genes. Where possible they also return S draws
or an approximate posterior.

### 2a. Full PALM (accurate engine, default)

- **Function:** `run_palm_fast(inputs, likelihood="nb", activity="common", use_m=False)`.
- **Sampler:** joint two-stage fit, NUTS, 2 chains × 500 warm-up + 500 draws, `target_accept=0.95`.
- **Model:**

      y_ng ~ NB(L_n · Σ_c π_nc softmax(log B_c + δ_nc G)_g, θ)

  δ is shared across types through the common activity prior. The treatment enters δ through β.
  π comes from a softmax over η.
- **Output used downstream:** posterior draws of π, thinned to 100.
- **Evidence:** best fractions on PBMC (RMSE 0.062 against 0.096 for cellGeometry). Ties on OneK1K
  (0.049 vs 0.048). As a host for reallocation it gives the highest activity ρ on both datasets.
- **Likelihood: NB (decided, O2).** quasi+sandwich is equivalent on every metric, so it remains an option.

### 2b. PALM-lite (fast engine)

- **Model:** multinomial maximum likelihood, y_n ~ Mult(n_n, π_n B), fitted by EM:

      π_nc ← π_nc · Σ_g (y_ng / (π_n B)_g) B_cg / n_n

  Run to `max |Δπ| < 1e-8` or 2000 iterations, with SQUAREM acceleration (`core/realloc.em_fractions` defaults;
  corrected 2026-12-02, the earlier text said 1e-10 / 500).
- **Uncertainty:** none from the EM itself. Fraction error enters through `calib fr` (section 4.1, step 5).
  Bootstrap draws were tested and add nothing (O4).
- **Evidence, PBMC, 10 splits:** fraction RMSE 0.076 and activity ρ 0.830, in 5–15 s per split. That is
  cellGeometry's level, against 0.117 and 0.791 for NNLS.
- **To do:** vectorise or accelerate the EM (SQUAREM). Target: under 1 s.

### 2c. External fractions (module mode)

- **Input:** any method's fractions (cellGeometry, InstaPrism, CIBERSORTx, …).
- **Unit harmonisation:** convert to *read* fractions on the modelled genes.
  - Methods that report cell fractions are converted with each type's mean library size from the
    reference, then `to_modelled_read_fractions`.
  - This conversion is required. Without it cellGeometry's fraction RMSE is 0.229; with it, 0.093.
- **Uncertainty:** draws if the method provides them. Otherwise pass the method as a fraction function so
  `calib fr` can run it on the calibration bulks. If neither is possible, the intervals undercover
  (NNLS: 0.78 instead of 0.88).
- **Design:** `research_plan.md` §3.8. The planned API is `pb.program_deconvolution(...)`.

---

## 3. Step 2: activity by posterior reallocation

For each fraction draw π^(s):

    w_ncg = π_nc B_cg / Σ_c' π_nc' B_c'g                 (share of gene g's reads from type c)
    X_ncg = y_ng · w_ncg                                (reallocated counts)
    δ̂^(s)_nc = estimate_delta(X_n c ·, B_c, G)           (multinomial ML shift of X_nc against B_c,
                                                          ridge 1e-3, Newton steps)

**Point estimate:** the median over draws. The draws are kept for step 3.

**Fixed choices:**
- The profiles used for splitting are the reference B, not program-shifted profiles. Shifted profiles were
  worse in every variant tried (section 6).
- `estimate_delta` is the single estimator used for PALM, for every baseline and for the truth. Methods
  therefore differ only in how they split the reads.
- `estimate_delta` uses Newton steps with backtracking line search (fixed 2026-10-28, section 7b).

**Evidence:**
- Gain over naive (whole bulk against each B_c): +0.065 ρ on PBMC and +0.09 to +0.106 on OneK1K
  (δ truth).
- This is close to the oracle, i.e. reallocation with the true π: 0.869 on PBMC, 0.750 on OneK1K.

**Known limit:**
- Reallocation attenuates. Own-type gain is about 0.4 even with the oracle π.
- It leaks the other types' shifts into minor types.
- This is why step 3 recalibrates rather than reporting δ̂ raw.

---

## 4. Step 3: calibration, intervals, effects

### 4.1 Calibration set (built from the reference, no extra data)

1. **Donors.** Take the reference donors that are not bulk donors and have every cell type at ≥ 20 cells.
   Use one specimen per donor and at most 300 donors.
2. **Folds.** Split the donors into K = 5 folds. For fold k, compute B_k from the *other* reference
   donors only.
3. **Thinning.** Binomially thin each calibration specimen's per-type counts 50/50.
   - Half 1, summed over types, is a synthetic bulk. Its true read fractions are π.
   - Half 2 gives the truth: d = `estimate_delta(half 2, B_k)`.
4. **Estimate.** Compute d̂ = reallocation of half 1 with the true π and B_k.

5. **Fraction error.**
   - Engines with draws (PALM): d̂ uses the true π. Fraction error is added at test time from the draws
     (4.3).
   - Engines without draws (PALM-lite, external): d̂ uses the engine's *own* fractions, estimated on the
     synthetic bulk with B_k (`calib fr`). The calibration map and its residuals then include fraction
     error.

### 4.2 Calibration map

- **Model:** per (c, p), a ridge regression (λ = 1e-3, intercept unpenalised) d_c,p ~ 1 + d̂_c,p.
  - This "own type" form is the default: one slope and intercept.
  - The "all types" form (d_c,p ~ 1 + d̂_·,p) performs the same (coverage 0.87 vs 0.88, FSR 0.07 vs
    0.09). It is kept as an option.
- **Out-of-fold residuals:** computed with the same 5 donor folds.
- **Final map:** fitted on all calibration donors and applied to every draw δ̂^(s).

### 4.3 Activity: point and 90% interval

    δ̃ = f(median δ̂)
    half-width = sqrt( q_c,p² + h_n,c,p² )

- q_c,p is the split-conformal quantile of |out-of-fold residual| at level ⌈(n+1)·0.9⌉/n.
- h is the half-width of the 5–95% range of f(δ̂^(s)) over fraction draws. It is 0 when an engine has no
  draws.

### 4.4 Effects

- **Point:** β̃ = design(δ̃). This is the treatment contrast per (c, p), with covariates if given.
- **Variance, three parts:**
  1. Bootstrap over calibration donors, 200 refits of f: coefficient uncertainty.
  2. Residual variance σ²_c,p × (1/n₁ + 1/n₀).
  3. Variance of design(f(δ̂^(s))) over fraction draws.
- **Interval: stratified conformal (decided, O3).**
  - For each type c' and program p, split random two-thirds subsets of the calibration donors at the median
    of the true d_c',p.
  - The contrast of out-of-fold residuals between the halves gives one pseudo-effect error for every
    (c, p). This includes leakage from a real effect in c'.
  - q^β_c,p is the 90% conformal quantile of |pseudo-effect error|, rescaled to the test group sizes.
  - Half-width = sqrt( q^β² + z²·(bootstrap var + fraction-draw var) ).
- **Calls:** an effect is called when its interval excludes 0.

**Evidence (PALM NB, 4 priors × 10 splits):**

| | Effect cov90 | False sign rate (calls) |
|---|---|---|
| PBMC, normal interval | 0.70 | 0.07 (33) |
| PBMC, stratified | 0.88 | 0.05 (19) |
| OneK1K (near-null contrast), normal | 0.81 | 12.8 false calls |
| OneK1K, stratified | 1.00 | 1.8 false calls, intervals about 2.7× too wide |

**Refinement (implemented 2026-10-28; full results pending):** the leakage-aware width (`lk`, section 7b).
It is a candidate to replace the stratified interval. Point estimates are unchanged by any interval choice.

### 4.5 Unmixed effects (`estimator="unmix"` / `"auto"`; added 2026-10-28, `core/unmix.py`)

**Problem found on MIX-Seq (McFarland, idasanutlin):** p53 rises in 3 of 6 lines (+0.36 to +0.68), but the
reallocated effect is +0.33 to +0.46 in **every** line.
- **Cause:** reallocation splits each gene's reads with the unshifted profiles B. A shift in type k multiplies
  every type's reallocated profile by nearly the same mixture-averaged factor. On these mixtures a type keeps
  about 30% of its own shift; the rest spreads evenly.
- **Consequence:** no per-sample map can undo this (one bulk does not say which type moved). Calibration
  rescales it (AUROC 0.89, 1 of 3 responders called); planted shifts in the calibration set (section 4.1
  option `n_plant`) do not fix it either (tested: coverage up, localisation not).
- **What identifies it:** across samples, the leakage depends on the fractions, which vary.

**Estimator:**
1. **Leakage operator** A_n = ∂(reallocated activity)/∂(true shift), per sample, in closed form (linearisation
   of estimate_delta at the reference):
   A_nc·k· = π_nk S_c⁻¹ [G diag(v) Gᵀ − (Gv) m_kᵀ − m_c (Gv)ᵀ + (1ᵀv) m_c m_kᵀ],
   v = B_c ∘ B_k / (π_n B), m_k = G B_k, S_c = G diag(B_c) Gᵀ − m_c m_cᵀ.
   - All programs jointly (cross-program leakage: shared genes and the joint fit). Without it, simulated errors
     were 2× larger.
   - Checked against finite differences (max error 0.001); a lone type gives the identity.
2. **Regression across samples**, all programs stacked:
   d̂_ncq = a_cq + Σ_kp A_ncqkp (γ_kp + T_n β_kp [+ covariates, donor effects]) + e.
   - β_kp = m_p + u_kp: type effects shrunk toward a shared effect by a ridge on u (and on the baseline
     deviations), sized by REML. A shared response selects strong shrinkage.
3. **Nonlinear correction:** the linear operator under-predicts leakage by about 25% for drug-sized shifts.
   Chord iterations with the exact forward model (shifted profiles mixed, then reallocated):
   working response d̂ − (F(Tβ) − F(0)) + A Tβ. Only the treatment part enters (the baseline is confounded with
   the intercepts). Stops if a step grows (keeps the last contracting step).
4. **Intervals:** cluster bootstrap (donors, else samples within arms), a fraction draw per replicate.
   Widened to max(t, q) standard errors, where q is the 90% quantile of studentised errors in simulated cohorts
   (next point).
5. **Design check (`design_check`):** about 10 synthetic cohorts with **this study's** fractions, treatment and
   size, built from the reference specimens' real per-type counts, with planted null / shared / localised
   effects sized to the study (2 × the largest calibrated effect per program). It measures the RMSE of
   unmixing vs calibrated reallocation per program, and q. `auto` unmixes the programs where unmixing wins.

**Ruled out on the way:**
- GLS with a per-sample random-shift covariance (τ² A Aᵀ + σ² I): worse on MIX-Seq (r 0.72 vs 0.94).
- Sample-level shared random effects: worse.
- Cross-validated shrinkage: too noisy with few samples.

**First results (split 0, PROGENy-7, PALM posterior fractions):**

| | RMSE | r | Effect cov90 | p53 responder AUROC | p53 calls (3 true) |
|---|---|---|---|---|---|
| MIX-Seq idasanutlin, calibrated (`diff`) | 0.084 | 0.89 | 0.62 | 0.89 | 1 |
| MIX-Seq idasanutlin, `unmix` | 0.056 | 0.94 | 0.83 | 1.00 | 3 (+ BICR31, true +0.12) |
| MIX-Seq idasanutlin, `auto` (NFkB, p53 unmixed) | 0.051 | 0.95 | 0.67 | 1.00 | 3 |

- **When it does not help:** with few samples (Kang: 14) or tiny effects (PBMC), unmixing is noisier than
  calibrated reallocation (Kang JAK-STAT r 0.83 vs 0.98). This is why `auto` exists.
- **Cost:** about 5 minutes per study (bootstrap with nonlinear refits, plus the design check).

#### 4.5b Development loop on real perturbations (2026-10-28 evening, `scripts/experiments/causal_loop.py`)

Scoreboard: every estimator (none removed) on four real datasets with a known answer, splits 0–2.

**Targets:**
- coverage of 90% intervals ≥ 0.85;
- r ≥ 0.9, only where the truth has effects (max |β| ≥ 0.1; Zhang's truth is null, max |β| 0.05);
- calls on truly null pairs (|β| < 0.05) ≤ 0.1;
- known program: responder AUROC ≥ 0.95, and responders called with the right sign ≥ 0.9.

**Finding 1: the treatment response outside the programs is large, and it is the main bias.** The bulk log
fold change per gene, minus the one the true program shifts predict (forward model), has a spread well beyond
sampling noise (`offprogram_tau`):

| | τ per type and gene (log) |
|---|---|
| idasanutlin | 0.69 |
| trametinib | 0.58 |
| Kang | 1.0 |
| Zhang | 0 |

- It is the drug's response, the same in every treated sample, so it does not average out. Its projection
  leaks into reallocation and is amplified by unmixing. This is why the same pairs were missed in every split
  (LNCaP NFkB/TNFa, SNU1079 Hypoxia, BICR31 JAK-STAT).
- **Fix (`misfit=True`):** draw independent N(0, τ²) off-program log shifts per type and gene, push them through
  the exact forward model and the unmixing fit (fixed shrinkage, linear), and compare with what they do to the
  realised truth. The RMS error per (type, program) is added to the interval in quadrature (`misfit_sd`).
- The design check simulates cohorts with the same response, so `auto`'s choice and the widening of calibrated
  programs see it too. The unmixed intervals then use the t quantile alone (no simulated q).
- Split 0, unmix with PEV, without → with misfit:

  | | cov | null calls | known program |
  |---|---|---|---|
  | idasanutlin | 0.71 → 0.95 | 0.30 → 0.04 | 3 p53 responders still called |
  | trametinib | 0.81 → 1.00 | 0.28 → 0.06 | MAPK called in every line |
  | Kang | 0.89 → 0.93 | 0.33 → 0.00 | JAK-STAT called in Monocyte, T |

**Finding 2: shrinkage bias.** A type whose effect differs from the others (trametinib RCC10RGB) is pulled to the
shared mean, and a bootstrap at a fixed λ does not see that. **Fix (`pev=True`):** se = max(bootstrap sd,
prediction-error sd), where the prediction-error variance is σ²(Z'Z+Λ)⁻¹ at the REML λ.

**Finding 3: Kang's minor types are not identifiable from bulk.**
- B cells are 4% of reads and keep 8% of their own shift; NK cells keep 22%. Fractions barely vary across
  14 samples (sd 0.01–0.07), and the mean operator's smallest singular value is 0.01.
- The forward model fits Kang almost exactly (contrast residual ≤ 0.005). Reallocation still turns any per-type
  JAK-STAT effect into about 0.32 in every type.
- Calibrated reallocation is close only because the true effects happen to be nearly shared (0.26–0.35). Honest
  intervals for B and NK are wide, so TPR ≤ 0.5 there is the right answer, not a failure of validity.
- Tried and kept as options (not defaults), none of which made B or NK identifiable:
  - separate REML λ for the baseline and the effect deviations (`separate=True`), or per program
    (`"program"`, coordinate ascent);
  - simulation-calibrated intervals in place of the calibrated ones (`sim_widen="replace"`; wider on Kang).

**Direct engine, two options** (`direct_kw`):
- `weights="nb"`: quasi-likelihood. A weighted Poisson likelihood with each sample's depth profiled out, which is
  unbiased for any fixed weights, with NB weights 1/(1+φ_g μ_g). The multinomial lets a few deep genes steer
  every effect. Kang RMSE 0.26 → 0.11, r 0.57 → 0.86; idasanutlin 0.11 → 0.10.
- `gene_offset=True`: a per-gene log offset shared by the types, a batch correction. It recovers a planted
  gene-wise batch difference, but on real data it is worse (Kang RMSE 0.16): the mismatch is type-specific.
- Coverage is still 0.3–0.6. The off-program response biases the direct likelihood too, and it has no misfit term
  yet.

**Scoreboard, splits 0–2** (`benchmarks/dev/causal_loop_summary.txt`; PALM posterior fractions throughout,
trametinib's earlier PALM-lite rows kept in `causal_loop/lite/`):
- The TPR target is truth-based: known-program pairs with |β| ≥ 0.1, called with the right sign.
- The label "MAPK down in every line" is wrong for LNCaP: its true MAPK effect is −0.04, so calling it would be
  a null call. The label-based TPR stays in the table.

| | coverage | r | null calls | AUROC | TPR (truth) | pass |
|---|---|---|---|---|---|---|
| idasanutlin, `diff` | 0.63 | 0.89 | 0.01 | 0.89 | 0.25 | – |
| idasanutlin, `unmix` | 0.83 | 0.92 | 0.11 | 1.00 | 0.92 | – |
| idasanutlin, **`auto_m`** | 0.92 | 0.92 | 0.05 | 1.00 | 0.92 | **yes** |
| idasanutlin, `unmix_m` | 0.96 | 0.92 | 0.06 | 1.00 | 0.92 | yes |
| trametinib, `diff` | 0.67 | 0.86 | 0.00 | – | 0.07 | – |
| trametinib, `unmix` | 0.91 | 0.92 | 0.28 | – | 1.00 | – |
| trametinib, **`auto_m`** | 0.97 | 0.91 | 0.035 | – | 1.00 | **yes** |
| Zhang (null truth), **`auto_m`** | 0.99 | – | 0.01 | – | – | **yes** |
| Kang, `diff` | 0.99 | 0.96 | 0.00 | – | 0.25 | – |
| Kang, `auto_m` | 1.00 | 0.96 | 0.00 | – | 0.00 | – |
| Kang, `unmix_m` | 0.96 | 0.49 | 0.00 | – | 0.50 | – |
| Kang, `direct_nb` | 0.57 | 0.85 | 0.36 | – | 1.00 | – |

- **Validity:** `auto_m` meets every validity target on all four datasets (coverage ≥ 0.92, null calls
  ≤ 0.05).
- **Power:** it meets every target on three of them. Kang misses only on power, for B and NK (finding 3). The
  only engine that calls them, `direct`, does so with invalid intervals.
- Taking the narrower of the `unmix_m` and `auto_m` intervals per pair (emulated offline) does not change Kang
  (TPR 0.5, r 0.52).
- **Default since 2026-10-29 (`program_deconvolution`, `UNMIX_DEFAULTS`):** `estimator="auto", unmix_kw=dict(pev=True, misfit=True)`. Fast setting: `estimator="diff"`. Experiment scripts pin `pev=False, misfit=False` for the older scoreboard rows.

**Scoreboard estimator names** (`causal_loop.ESTIMATORS`):
- diff, ols_pair;
- unmix;
- auto (with `sim_widen`), auto_nowiden, auto_pair, auto_sim, auto_sim_pair;
- unmix_m, auto_m, auto_m_pair (pev + misfit);
- direct, direct_pair, direct_nb.

### 4.6 Identifiability: the design limit (added 2026-11-02, `scripts/experiments/identifiability.py`)

**Model.** Reallocated activity of sample n, type c, program p (Step 2) is, to first order around the reference,
r_n = a + T_n A_n β + e_n, with A_n = `core.unmix.leakage_operator(pi_n, B, G)` ((C·P) × (C·P)), a per-(c, p)
intercept, β the true per-type program effects and e_n noise with within-arm sd s.

**Statement.** Stack X_n = [I, T_n A_n] / s. Every linear unbiased estimator of β has covariance at least
M = [(Σ_n X_nᵀ X_n)⁻¹]_ββ (Gauss–Markov). So, without extra assumptions (shrinkage, priors, a shared-response
constraint), no method detects β_cp below

MDE_cp = (z_0.95 + z_0.80) · sqrt(M_cp,cp)   (90% two-sided, 80% power).

- **Paired designs:** per-donor intercepts, removed by centring rows within donor (Frisch–Waugh–Lovell).
- **Fraction uncertainty:** MDE over the posterior draws of pi (q90 reported).

**What the limit depends on.** It is computed from the design alone, with no truth.
- **Fractions:** a rare type has small columns of A, so its MDE is large.
- **Composition spread across samples:** with identical compositions, types are separated only through the
  gene weights in A.
- **Program overlap between types:** this enters through A.
- **Noise and n:** MDE ∝ 1/sqrt(n).

**Checks** (`identifiability.py summary` and `power`; splits 0–2).

| Check | Result |
|---|---|
| Real effects (\|β\| ≥ 0.1) with \|β\| < MDE | 28; PALM called 0% |
| Real effects with \|β\| ≥ MDE | 73; PALM called 58% |
| Power: MDE vs n | ∝ 1/sqrt(n) |
| Power: composition spread | Halving the observed spread raises MDE ×1.7 (Zhang, 20 per arm: 0.13 → 0.21); doubling it lowers MDE ×0.6 |
| Kang, paired, 7 donors: median MDE | Monocyte 0.06, T 0.16, NK 0.21, B 0.83 |

Kang, n = 7: B cells (5% of reads) need about 200 donors per arm to reach 0.1. Figure:
docs/figures/talk/2_4_design_power.

**Efficiency gap (open).** Kang JAK-STAT in monocytes, split 0:
- True change 0.35; MDE 0.105.
- auto_m 90% interval: [−1.10, 1.83].
- auto_abs: [0.12, 0.62] (detected).
- Half-width: bound 0.07, auto_abs 0.25.

PALM is conservative here, not limited by the design.

### 4.7 Post-freeze decisions (2026-11-02, development splits 0–9)

**Interval allowance `sim_widen="abs"`: candidate default for freeze v2.**

auto_m (default) vs auto_abs, same 10 splits:

| Dataset | Unchanged flagged | Coverage | Real changes found | Width |
|---|---|---|---|---|
| idasanutlin | 0.041 / 0.041 | 0.924 / 0.943 | 0.89 / 0.90 | 0.280 / 0.261 |
| trametinib | 0.104 / 0.104 | 0.945 / 0.945 | 1.00 / 1.00 | 0.187 / 0.186 |
| Kang | 0 / 0 | 1.00 / 1.00 | 0.00 / 0.23 | 1.19 / 0.81 |
| Zhang | 0.034 / 0.038 | 0.971 / 0.961 | — | 0.166 / 0.118 |

It is equal or better everywhere.

**Trametinib, 0.104 unchanged flagged against a 0.10 target.** The rate is the same under both estimators.
- The calls come from the unmixed programs, not the allowance.
- Of 21 calls on |true| < 0.05 (199 such pairs), 13 are small real effects (0.02–0.05, right sign) and 8 are
  errors (4% of unchanged pairs).
- With |true| < 0.02 the rate is 0.091 (7/77).
- Errors cluster on strong shared MAPK responses, e.g. LNCaP p53 and COLO680N NFkB. This is likely nonlinear
  leakage that the linear operator misses.
- Not tuned further on these splits. The Tahoe plate-3 benchmark (several MEK, RAF and KRAS inhibitors) is
  the test.

**Shared-response readout v2** (`deconvolution.shared_response`, splits 0–2):
- Common interval: adds between-type heterogeneity τ²/C (random effects).
- "differs": needs the deviation interval clear of ±margin/2.

| Metric | Before | After |
|---|---|---|
| "differs" on null deviations, idasanutlin | 0.052 | 0 |
| "differs" on null deviations, trametinib | 0.125 | 0.011 |
| "differs" found, idasanutlin | 0.85 | 0.77 |
| Common-effect coverage, idasanutlin | 0.62 | 0.71 (still below target) |
| Common-effect coverage, trametinib | 0.90 | 0.95 |

When the types differ strongly (idasanutlin p53), the "common" effect depends on the weighting, so report it
only for programs labelled shared or shared?.

**Program-level call (second tier), `shared_response(...)["net_change"]`:** up or down when the pattern is
shared or shared? and the common interval is clear of ±margin (0.1). Splits 0–2:
- Kang: 10 calls (JAK-STAT, NF-κB and TNF-α in every split, plus hypoxia once). In every one, every type
  truly moved in the same direction (|β| ≥ 0.05). The true common change was covered in 9 of 10.
- Idasanutlin: no calls.
- Trametinib: MAPK in 3 splits. The net change is right; LNCaP is flat.

This is how PALM reports a response that every cell type shares (interferon) when the types can't be
resolved one by one.

**Contributions readout (`program2cell.contributions`, added 2026-11-02).** It answers the question users start
from: a program changed in bulk; where does the change come from? It splits each program's bulk change
exactly into per-cell-type parts (the Shapley form of `core.equations.effect_decomposition`):
- **cells changed:** ½(π₀+π₁)(s₁−s₀);
- **more cells:** ½(π₁−π₀)(s₀+s₁);
- s_cp = Σ_g G_pg E_cg, with E = the reference profile before and `cell_profiles(B, β)` after.

Intervals come from Monte Carlo over the fraction draws and the effect intervals. Shares are meaningful only
where the total is clearly non-zero, and can leave 0–100% when cell types move in opposite directions.

Check against the answer key (`scripts/experiments/contributions_eval.py`, splits 0–2; truth from the
held-out cells with true read fractions):

| Dataset | Bulk total r: PALM / InstaPrism | Share mean abs error: PALM / InstaPrism | Contribution r: PALM / InstaPrism | "More cells" part: PALM / InstaPrism / truth | PALM share coverage |
|---|---|---|---|---|---|
| Kang (interferon) | 0.91–0.98 / 0.88–0.95 | **0.07–0.10** / 0.10–0.15 | **0.90–0.97** / 0.81–0.92 | 4–7% / 21–26% / 4–7% | 100% |
| Idasanutlin | 0.98–0.99 / 0.99 | 0.16–0.21 / 0.17–0.20 | **0.85–0.90** / 0.75–0.76 | 52–63% / 63–67% / 32–35% | 96–100% |
| Trametinib | ~0.99 / ~0.99 | 0.11–0.16 / **0.08–0.12** | 0.80–0.87 / **0.91–0.92** | 26–48% / 43–48% / 44–48% | 92–100% |

In McFarland the cell numbers are equal across arms, so the "more cells" part there is really *more reads*:
the drugs change each line's RNA output, which moves the read fractions. Read-share shifts are not always
cell-number shifts; report contributions as shares of the bulk *signal*.

**Partial pooling of per-type effects: ruled out (negative result, `scripts/experiments/pooling.py`).**
Method: random effects across types per program (DerSimonian–Laird, Q-profile upper τ), shrinking each
type's effect toward the common one.
- Kang improves: responders found 0.23 → 0.90, unchanged flagged 0.03, coverage 0.90.
- The cell lines break: unchanged flagged 0.23 (idasanutlin) and 0.22 (trametinib); coverage 0.59 and 0.67.
- Cause: PALM's intervals carry leakage allowances, not just noise, so the homogeneity test has no power. It
  pools types whose true effects differ by ±0.1.
- Estimating τ from noise-only standard errors (the design calculator) does not fix it: idasanutlin
  coverage 0.75, unchanged flagged 0.19.
- Shrinkage is honest only if the types' responses are exchangeable, which cell lines are not.

**Fair calling rules for the comparators (`scripts/experiments/fair_rules.py`, splits 0–2).** InstaPrism +
paired t-test:
- With q < 0.1 it flags 81–91% of unchanged pairs. The cause is bias, not noise: on idasanutlin the rate
  rises with the number of paired mixtures (24, 58, 79, 96% at 3, 5, 10, 20). Its mean |error| on unchanged
  pairs is 0.047 against a test standard error of ~0.005.
- With q < 0.1 and |change| ≥ 0.1 it flags 5–7% (PALM 0–5%).
- Threshold-free AUROC is similar (0.80/0.79, 0.93/0.95, 0.99/0.98).
- It still flags the p53-mutant lines in idasanutlin.
- Its 90% intervals cover 2–55% (PALM 92–100%).

Benchmarks report all three rules. The headline is coverage and attribution of non-responders, not the
q-only false-flag rate. The calibrated path's leakage allowance is a worst case
over simulated designs, while the bound assumes A is known. Closing this gap is the main power target: an
efficient estimator that also stays honest when A is misspecified.

### 4.8 Route choice for shared responses (2026-11-03, development splits; adopted in freeze v2)

**Problem.** With v1's rule (unmix where the simulated RMSE is lower), a response shared by every type made
the choice flip between splits:
- On Tahoe trametinib, split 1 unmixed and found 9 of 9 lines. Splits 0 and 2 kept calibrated reallocation
  and found none, because its leakage allowance gave half-widths of 0.31–0.38 around a true −0.26.
- More simulated cohorts (40) did not change this. For a shared shift both routes have similar RMSE, so the
  comparison is a near tie.

**Tried and rejected:**

| Variant | What it does | Result |
|---|---|---|
| `plant="shared"` (`auto_sh`) | design check plants the shared-response model's common effect plus deviations sized from the unmixed effects | flip moved instead of going away (Tahoe trametinib split 0 found 9/9, split 1 found 0); on Zhang (null) the noisy unmixed deviations made unmixing win and coverage fell to 0.82–0.89 |
| `choose="width"` (`auto_w`) | route with the narrower simulation-calibrated interval, by its mean over types | power up, but one badly identified type can slip through: Kang NK NF-κB unmixed to −1.34 [−1.96, −0.73], truth +0.15; Kang r 0.96 → 0.65 |
| `choose="width"`, per pair (`auto_wp`) | the same, per type × program | IFN-γ r 0.93 → 0.54 |

**Adopted: `choose="width_guard"` (`auto_wg` = `auto_v2`).** It is `choose="width"` plus a per-type guard. A type
whose unmixed effect lies outside its calibrated interval keeps the calibrated result. That interval is valid
but wide, so an unmixed value outside it means unmixing failed for that type.

Paired over the same splits (file: `benchmarks/dev/route_rule_2026-11-03.txt`; values are auto_abs → auto_wg):

| Dataset (splits) | Coverage | r | Calls on null pairs | Responders found (truth-based) |
|---|---|---|---|---|
| Kang (10) | 1.00 → 1.00 | 0.96 → 0.82 | 0 → 0 | 0.23 → **0.48** |
| McFarland idasanutlin (10) | 0.94 → 0.93 | 0.91 → 0.91 | 0.041 → 0.041 | 0.90 → 0.90 |
| McFarland idasanutlin, shift (3) | 0.95 → 0.95 | 0.86 → 0.89 | 0.045 → 0.030 | 0.67 → **1.00** |
| McFarland trametinib (10) | 0.95 → 0.96 | 0.89 → 0.91 | 0.104 → **0.070** | 1.00 → 1.00 |
| Zhang, null (10) | 0.96 → 0.99 | — | 0.038 → **0.008** | — |
| Parse IFN-γ (3) | 1.00 → 1.00 | 0.93 → 0.93 | 0 → 0 | — |
| Tahoe trametinib (3) | 0.98 → 0.97 | 0.79 → 0.75 | 0.010 → 0.020 | 0.33 → **0.89** |
| Tahoe encorafenib (3) | 0.95 → 0.95 | 0.48 → 0.48 | 0.007 → 0.014 | 0.67 → 0.67 |
| Tahoe RMC-6236 (3) | 0.98 → 0.95 | 0.80 → **0.64** | 0.009 → 0.009 | 0.93 → **0.82** |

**Reading:**
- The shared-change weakness is largely fixed: Tahoe trametinib, Kang and the shift test.
- False calls fall on the two datasets where they were highest.
- The cost is point accuracy where unmixing is noisier than calibrated reallocation: Kang r 0.82, below the
  0.9 target; RMC-6236 r and responders found.
- Coverage stays ≥ 0.93 everywhere.
- Not tuned further: the held-out v2 splits are the test.

---

## 5. Outputs

| Output | Shape | Notes |
|---|---|---|
| Fractions π | N × C | Median and 90% interval (draws, if the engine has them) |
| Activity δ̃ | N × C × P | Calibrated, with a 90% conformal interval |
| Effects β̃ | C × P | Per contrast, with a 90% interval and a call flag |
| Attribution / intrinsic vs composition | — | As in `palm_method_explained.md` §3.3–3.4, computed from δ̃ and π |
| Diagnostics | — | Sampler checks (full PALM), calibration set size, conformal q per (c, p) |

---

## 6. Ruled out (with evidence; for the paper's "what did not work")

| Variant | Result | Where |
|---|---|---|
| The joint model's own δ as activity | Lower than reallocation on the δ truth. It wins on the ULM truth by +0.10. **Kept as a secondary check, not reported as the activity.** | benchmarking §7 |
| Two-step fit (δ given η) as default | Does not improve fractions on OneK1K | benchmarking §7 |
| Independent (per-type) activity prior | Worse than the common prior | night2 run |
| EM and iterated reallocation (program-shifted split profiles) | Worse fractions and activity | dev_bench rows |
| PALM-lite with program-adjusted profiles | RMSE 0.087 vs 0.076; ρ 0.826 vs 0.830 | lite test |
| De-mixing by inverting the leakage Jacobian | No gain under either ridge | benchmarking §7 |
| Inverse calibration of effects | Effect r falls to 0.03 | benchmarking §5c |

---

## 7. Open items: results of the 2026-10-27 overnight run

**Setup.** `scripts/experiments/openitems.py`, dev splits 0–9, PBMC (COVID vs healthy) and OneK1K (sex
contrast). There are four prior sets: PROGENy-7, PROGENy-14, Hallmark and CollecTRI. Fraction sources are
PALM NB, PALM quasi+sw, PALM-lite, NNLS, cellGeometry and the true fractions. PALM was fitted once with
PROGENy-7 and its fractions were reallocated under each prior set. Summaries are in
`benchmarks/dev/openitems/summary_<dataset>__<prior>.txt`.

| ID | Decision | Status |
|---|---|---|
| O1 | PALM is fitted **once** with PROGENy-7. The prior set is applied afterwards, at reallocation. No default prior; PROGENy-7 is the fitting prior. | Decided |
| O2 | **Joint NB.** It ties quasi+sw everywhere and is slightly better on type-specific ρ on OneK1K. | Decided |
| O3 | **Stratified conformal effect intervals.** They fix coverage when real effects exist. They are too wide when effects are null (OneK1K); see the refinement below. | Decided, refinement open |
| O4 | Engines without draws: **calibrate with the engine's own fractions (`calib fr`).** No bootstrap. | Decided |
| O5 | OneK1K competitors are complete; see the table below. | Done |
| O6 | Kang IFN-β validation. Design in section 7b. | Running (2026-10-28) |

### O1: fitting once, and what richer priors do

**Transfer is valid.** On PBMC Hallmark split 0:
- PALM's native Hallmark fit took 3.5 h and gave ρ 0.787, fraction RMSE 0.067.
- PALM fractions fitted with PROGENy-7 and reallocated under Hallmark gave ρ 0.789, RMSE 0.068.

**Paired difference, PALM NB minus the other engine.** Raw reallocation activity ρ across samples, 10
splits, 95% CI:

| Dataset | Prior | vs cellGeometry | vs PALM-lite | vs NNLS |
|---|---|---|---|---|
| PBMC | PROGENy-7 | +0.017 [+0.009, +0.026] | +0.004 [−0.003, +0.011] | +0.072 |
| PBMC | PROGENy-14 | +0.007 [+0.004, +0.009] | +0.005 [+0.002, +0.008] | +0.030 |
| PBMC | Hallmark | +0.002 [−0.003, +0.007] | +0.011 [+0.005, +0.017] | +0.165 |
| PBMC | CollecTRI | +0.012 [+0.008, +0.016] | +0.005 [+0.001, +0.009] | +0.066 |
| OneK1K | PROGENy-7 | +0.025 [+0.018, +0.033] | −0.008 [−0.019, +0.003] | +0.082 |
| OneK1K | PROGENy-14 | +0.020 [+0.012, +0.029] | +0.019 [+0.009, +0.029] | +0.159 |
| OneK1K | Hallmark | +0.001 [−0.007, +0.010] | +0.045 [+0.036, +0.055] | +0.197 |
| OneK1K | CollecTRI | +0.014 [+0.007, +0.020] | +0.006 [−0.001, +0.012] | +0.045 |

**Reading:**
- **Fraction error matters a lot for richer priors, but only until fractions are "good".**
  - Against NNLS (fraction RMSE 0.07–0.15), PALM gains up to +0.20 ρ on Hallmark.
  - Against cellGeometry and PALM-lite (RMSE 0.04–0.10), the gain is 0 to +0.025 on ρ.
  - On type-specific ρ and effect r the differences are mostly within CI. PBMC PROGENy-7 is the
    exception: +0.05 type-specific ρ vs cellGeometry.
- The split-0 impression that "PALM's lead grows with richer priors" held **against NNLS only**.
- PALM is never worse than any engine on ρ. It is significantly better than cellGeometry in 6 of 8
  settings, and better than or tied with PALM-lite in 7 of 8.
- **Consequence for the paper:**
  - Most of the activity gain comes from steps 2–3 (reallocation and calibration), which work with any
    good fractions.
  - PALM's own fit adds a small, consistent gain and the fraction uncertainty.
  - The module framing (section 2c) is the stronger story.

### O2: likelihood

PBMC and OneK1K, pooled over the 4 priors × 10 splits, `calib` row:

| | PBMC ρ | PBMC spec | PBMC act cov | PBMC eff cov (strat) | OneK1K ρ | OneK1K spec |
|---|---|---|---|---|---|---|
| joint NB | 0.809 | 0.519 | 0.855 | 0.877 | 0.684 | 0.491 |
| joint quasi+sw | 0.810 | 0.514 | 0.859 | 0.859 | 0.682 | 0.469 |

They are equivalent. NB is the default because it is simpler (no sandwich) and slightly better on
OneK1K type-specific ρ.

### O3: effect intervals

Pooled over the 4 priors × 10 splits, PALM NB, own-type calibration:

| Effect interval | PBMC cov90 | PBMC iscore | PBMC FSR (calls) | OneK1K cov90 | OneK1K iscore | OneK1K calls (all false*) |
|---|---|---|---|---|---|---|
| raw (draws only) | 0.15 | 0.67 | 0.17 (58) | 0.22 | 0.14 | 49 |
| normal (section 4.4) | 0.70 | 0.27 | 0.07 (33) | 0.81 | 0.054 | 12.8 |
| random-split conformal | 0.70 | 0.27 | 0.07 (33) | 0.81 | 0.053 | 12.6 |
| **stratified conformal** | **0.88** | **0.25** | **0.05 (19)** | 1.00 | 0.146 | 1.8 |

\*On OneK1K every true |β| ≤ 0.1, so every call is a false discovery (FDR = 1). The sex contrast is close to
null.

- **Random-split conformal equals the normal interval.** The shortfall therefore comes from error that
  moves with the effect, i.e. leakage and nonlinearity, not from heavy tails.
- **Stratified conformal fixes PBMC** and improves its interval score. It removes about 85% of OneK1K's
  false calls.
- **But it is about 2.7× too wide when effects are null.** The pseudo-contrasts split donors at the median
  of a type's true activity, which is a larger effect than most real contrasts.
- **Refinement (to do):** a leakage-aware width. On the calibration set, regress the pseudo-contrast
  residual of (c, p) on the stratifying contrast of each type c'. At test time, add
  Σ_c' L_cc'·|β̃_c'| instead of the worst-case quantile. Effects that are actually small then get narrow
  intervals.
- Own-type calibration is kept as the default. The "all types" variant lowers PBMC ρ by about 0.01 and
  does not change coverage.

### O4: fraction uncertainty for engines without draws

Activity cov90, pooled over priors:

| Engine | PBMC calib | PBMC calib fr | OneK1K calib | OneK1K calib fr |
|---|---|---|---|---|
| PALM-lite, bootstrap draws | 0.845 | 0.872 | 0.860 | 0.902 |
| PALM-lite, point only | 0.845 | 0.872 | 0.860 | 0.901 |
| NNLS | 0.780 | 0.879 | 0.807 | 0.901 |
| PALM NB (posterior draws) | 0.855 | — | 0.878 | — |

- **Bootstrap draws for PALM-lite change nothing.** Drop them.
- **`calib fr` gives nominal activity coverage for any engine.** It recomputes the calibration set's d̂ with
  the engine's own fractions on the synthetic calibration bulks. With `calib fr all` it even recovers
  point accuracy for a poor engine: NNLS on OneK1K goes from ρ 0.563 to 0.646.
- **Still to do:**
  - PALM's own activity coverage is 0.855 on PBMC.
  - Option: run `calib fr` with PALM-lite as a proxy for PALM's fraction error. It is conservative, because
    PALM-lite's error is larger.

### O5: OneK1K competitors (PROGENy-7, dev_bench rows)

cellGeometry is over 10 splits.

| Method | Fraction RMSE | ρ | Type-specific ρ | Effect r | Runtime |
|---|---|---|---|---|---|
| PALM NB, posterior realloc | 0.046 | 0.751 | 0.531 | 0.771 | ~10 min |
| cellGeometry with cells | 0.053 | 0.745 | 0.462 | 0.724 | 71 s |
| True fractions + realloc | 0 | 0.750 | 0.502 | 0.789 | |

- On OneK1K every good method sits at the true-fraction ceiling (ρ about 0.75). The dataset cannot
  separate them.
- PBMC (splits 0–2) does separate them:

  | PBMC, splits 0–2 | ρ | Fraction RMSE |
  |---|---|---|
  | PALM | 0.859 | 0.059 |
  | cellGeometry | 0.850 | 0.087 |

- PBMC, where real effects exist, is the informative dataset. Kang (O6) would be a second one.

---

## 7b. Second round (2026-10-28): fixes, Kang, CIBERSORT, new interval variants

### Bug fix: `estimate_delta` did not converge for strong responses with large weights

**The bug.** Newton steps were capped at ±1 per coordinate.
- PROGENy weights are raw: up to about 17, for IFIT1 in JAK-STAT.
- So a capped step moved a gene by up to e¹⁷, and the iteration cycled between δ = 0 and δ = 1.
- After 100 iterations it returned whichever end it was on.

**The fix.** Newton steps with per-profile backtracking line search. The log-likelihood is concave, so this
always converges. A regression test, `test_estimate_delta_large_weights_converge`, fails on the old code
(returns 0.0) and passes on the new (0.300).

**Impact on split 0** (old vs new on the truth δ):

| Dataset / prior | Entries changed > 0.01 | Old–new correlation |
|---|---|---|
| Kang, PROGENy-7 | 50% | −0.07. The truth was wrong: the IFN-β effect showed up on p53 (+1.4) instead of JAK-STAT (≈0). It is now JAK-STAT +0.26 to +0.35 in all types, p53 ≈ 0. |
| PBMC, PROGENy-7 | 1.2% (max change 2.2) | 0.99. COVID samples with strong interferon responses. |
| PBMC and Kang, Hallmark; OneK1K, both priors | 0 | 1.00. Weights of ±1 never trigger it. |

**What has to be redone:**
- PBMC PROGENy results (truth, baselines, reallocation rows, competitor activity) are being recomputed in
  the v2 run.
- The old files are in `benchmarks/dev/pbmc{,__progeny14}/old_estimator/`.
- Section 7's PBMC PROGENy numbers are slightly contaminated. The conclusions are unlikely to change
  (old–new correlation 0.99), but the v2 numbers replace them.
- PALM's own model δ (sampled) was not affected.

### Kang IFN-β benchmark (O6)

**Data.** Kang et al. 2018 via `pertpy` (`pt.dt.kang_2018()`): 24,673 PBMCs from 8 lupus donors, control
vs IFN-β stimulated, raw counts. Built by `scripts/experiments/build_kang.py` into
`data/kang/kang_pseudobulk.h5ad`.
- **Cell types:** mapped to the dev_bench types. CD4/CD8 T → T cell; CD14+/FCGR3A+ Mono → Monocyte;
  B and NK kept. DC and megakaryocytes are dropped.
- **Pseudo-replicates:** each donor × condition is split into max(1, n_cells // 600) specimens. That gives
  35 specimens, each with ≥ 20 cells of every type.

**Design** (`DATASETS["kang"]` in `scripts/dev_bench.py`):
- 4 test donors per split, with **all** their specimens. Stim and ctrl are paired, giving 14–20 bulk
  samples.
- The reference and the calibration set come from the other 4 donors' **control** cells only
  (`make_benchmark(ref_filter=("label", "ctrl"))`). This mimics a resting reference atlas, so the IFN-β
  response is entirely "program activity".
- Calibration uses all of a calibration donor's control specimens, with folds by donor.
- **Competitors needing single cells** (cellGeometry, InstaPrism) use the reference donors' control cells,
  `data/kang/kang_ctrl_cells.h5ad`, through `--cells`.
  - With only 4 control donors, there are too few pseudo-bulk rows: cellGeometry's `cellMarkers` failed on
    split 1.
  - The split-0 cellGeometry row below used pseudo-bulk rows. That file was moved to `kang/rows_ref/`.

**Split 0, PROGENy-7:**

| | Fraction RMSE | ρ | Type-specific ρ | Effect r | Localisation |
|---|---|---|---|---|---|
| PALM NB + realloc | 0.034 | 0.762 | 0.469 | 0.976 | 0.71 |
| cellGeometry | 0.079 | 0.702 | 0.438 | 0.977 | 0.57 |
| CIBERSORT | 0.084 | 0.715 | 0.438 | 0.978 | 0.71 |
| NNLS + realloc | 0.095 | 0.705 | 0.322 | 0.971 | 0.43 |
| True fractions + realloc | 0 | 0.749 | 0.480 | 0.975 | 0.71 |

- Effects are large and shared by every type, so effect r is easy (about 0.97 for all methods).
- Activity ρ and type-specific ρ separate the methods, and PALM's fractions are 2–3× more accurate.

### CIBERSORT

- **Code:** `compare.methods.cibersort`. It runs the published R script v1.02 (`compare/R/CIBERSORT.R`,
  through `compare/R/run_cibersort.R`; needs e1071 and preprocessCore, both now in palm-r).
- **Algorithm:** nu-SVR with a linear kernel, nu ∈ {0.25, 0.5, 0.75}, best by RMSE.
- **Signature:** the R script cannot build one (that is CIBERSORTx), so `cibersort_signature` uses an
  LM22-style stand-in. For each type it takes the 100 genes with the largest log2 fold change over the
  highest other type, with ≥ 10 CPM, using reference CPM over all genes.
- **Fractions:** mixture is bulk CPM, QN off. The weights are read fractions over all genes and are moved to
  the modelled genes.
- **Activity:** by reallocation, as for cellGeometry.
- **Speed:** about 1–5 s per split.
- **PBMC split 0:** fraction RMSE 0.135, ρ 0.793 (NNLS 0.109 and 0.810).

### New pipeline variants (in `scripts/experiments/openitems.py`)

- **Leakage-aware effect width (`calib lk`, `calib lk+`).**
  - On the calibration set, per program p, regress each type's out-of-fold residual on all types' true
    activity; this gives L_cc'p.
  - Width = random-split conformal width (combined with bootstrap and fraction-draw variance) +
    Σ_c' |L_cc'p| · |β̃_c'p|.
  - `lk+` uses |β̃| + z·se instead of |β̃|.
  - Null effects get the plain width; real effects get the leakage they would cause.
- **Proxy fraction error (`calib px`).** For engines without a fraction function (PALM, cellGeometry,
  CIBERSORT, InstaPrism), the calibration set's d̂ is computed with PALM-lite fractions. This is
  conservative, because PALM-lite's error is at least as large.
- **Competitor sources:** `comp:<name>` reads any dev_bench competitor's saved fractions and reallocates.

**Two-split preview** (PROGENy-7, old estimator; PALM NB):

| | PBMC eff cov | PBMC iscore | OneK1K eff cov | OneK1K iscore |
|---|---|---|---|---|
| normal | 0.84 | 0.112 | 0.84 | 0.021 |
| stratified | 0.91 | 0.139 | 1.00 | 0.054 |
| leakage-aware (`lk`) | 0.96 | 0.118 | 1.00 | 0.023 |

- `lk` reaches coverage without the over-width on near-null effects.
- `calib px` raised PALM's activity coverage slightly: PBMC 0.89 → 0.90, OneK1K 0.86 → 0.88.

### v2 run (started 2026-10-28 09:55)

**Launchers** are in the session scratchpad. **Logs:** `benchmarks/dev/v2_bench.log` and
`benchmarks/dev/v2_oi.log`.
- **dev_bench:**
  - Kang splits 0–9: baselines, CIBERSORT, PALM joint NB, and cellGeometry on control cells.
  - PBMC baselines and cellGeometry redone with the fixed estimator, plus CIBERSORT and PROGENy-14
    baselines.
  - OneK1K CIBERSORT.
  - `rescore` of PBMC.
- **openitems_v2:** Kang, PBMC and OneK1K × PROGENy-7, Hallmark, PROGENy-14 and CollecTRI.
  - Sources: PALM NB, PALM-lite, NNLS, cellGeometry, CIBERSORT, true fractions.
  - Summaries: `benchmarks/dev/openitems_v2/summary_<dataset>__<prior>.txt`.

---

## 8. Implementation status (2026-10-28)

| Part | Where | Status |
|---|---|---|
| Full PALM fit | `program2cell.bayes.twostage.run_palm_fast` | Done |
| Gene selection (Fisher) | `program2cell.core.data.select_genes` | Done |
| `estimate_delta` | `program2cell.core.scores` | Done; line-search fix 2026-10-28 |
| Posterior reallocation | `program2cell.reallocate`, `realloc_counts` (`core/realloc.py`) | Done; accepts draw axes; fraction floor 1e-4 |
| PALM-lite EM | `program2cell.em_fractions` (`core/realloc.py`) | Done; SQUAREM-accelerated, under 1 s per split |
| Calibration set | `program2cell.build_calibration_set`, `calibration_from_table` (`core/calibrate.py`) | Done; folds by donor, `ref_filter`, `all_specimens` |
| Calibration map, intervals | `program2cell.Calibrator` | Done; activity: conformal; effects: `normal`, `conf`, `strat`, `lk`, `lk+`, `lka` |
| Module API | `program2cell.program_deconvolution` → `DeconvolutionResult` (`deconvolution.py`) | Done |
| Tests | `tests/test_deconvolution.py` (7 tests, simulated studies) | Pass; quick suite 55/55 |

**Using the module:**

    import program2cell as pb
    inp = pb.prepare_inputs(bulk, reference, programs, treatment=T)
    cal = pb.calibration_from_table(table, bulk_donors, inp.cell_types, inp.genes, inp.Gmat)
    res = pb.program_deconvolution(inp, cal, engine="palm")             # or engine="lite"
    res = pb.program_deconvolution(inp, cal, fractions=other_method_pi)  # any method's read fractions
    res.table("effects")                                                 # effect, lo, hi, called

How fraction error enters the intervals is chosen automatically:
- PALM draws: calibration with the true fractions, plus the spread over draws.
- A fraction function (PALM-lite): the engine's own fractions on the calibration bulks.
- An external point estimate: PALM-lite as a proxy.

**Two changes made while packaging:**
- **Own-type slope shrinkage.**
  - The calibration slope of each (c, p) is shrunk toward 1 with the weight of 5 specimens and floored at
    0.05.
  - On Kang (11 calibration specimens) one slope was −1.2, which reversed that pair's ranking: calibrated
    ρ 0.724 vs raw 0.762. With shrinkage, calibrated ρ is 0.764 and effect r goes from 0.908 to 0.948.
  - PBMC (86 specimens) has no negative slopes and barely changes.
  - The `openitems_v2` script still uses the old unshrunk map, so its Kang calibration rows may carry flipped
    slopes; use `benchmarks/dev/intervals/` for Kang.
- **`lka`: asymmetric leakage-aware effect interval.**
  - The own-type leakage slope L_cc is attenuation: a known-direction shrink toward 0, estimated 0.87 vs true
    1.13 in a simulation.
  - Symmetric widening by L·|β̃| (`lk`) therefore costs real effects their power: the planted effect was
    missed in 2 of 3 simulated studies.
  - `lka` widens both sides only by the other types' leakage and extends the side away from zero to the
    de-attenuated value β̃/(1 − L_cc).
  - **Simulations, 3 studies:**

    | Interval | Coverage | Planted effect called |
    |---|---|---|
    | normal | 0.17–0.50 | 3/3 |
    | strat | 0.50–0.67 | 3/3 |
    | lk | 1.00 | 1/3 |
    | lka | 0.83–1.00 | 3/3 |

  - **Real data:** `scripts/experiments/intervals.py` runs Kang, PBMC and OneK1K × PROGENy-7 and Hallmark ×
    10 splits through the package, for PALM and PALM-lite. Results go to `benchmarks/dev/intervals/`. The
    run started 2026-10-28 11:25.

### Interval decision (2026-10-28, `benchmarks/dev/intervals/summary.txt`)

**Data:** packaged pipeline, PALM draws, 10 splits × Kang, PBMC and OneK1K × PROGENy-7 and Hallmark.

**Effect coverage (calls per split):**

| Interval | Kang P7 | Kang Hallmark | PBMC P7 | PBMC Hallmark | OneK1K P7 (null) | OneK1K Hallmark (null) |
|---|---|---|---|---|---|---|
| normal | 0.78 (19) | 0.55 (36) | 0.69 (14) | 0.75 (36) | 0.83 (7.4 false) | 0.76 (13 false) |
| strat | 0.80 (19) | 0.58 (34) | 0.90 (7.2) | 0.90 (24) | 1.00 (2.1), iscore 2.4× | 1.00 (2.4), iscore 2.4× |
| **lk** | **0.98 (5.3)** | **0.89 (9)** | **0.93 (2.9)** | **0.97 (8.2)** | **0.96 (2.3)** | **0.93 (5.6)** |
| lka | 0.98 (10) | 0.85 (15) | 0.90 (6.4) | 0.95 (19) | 0.93 (4.8) | 0.88 (9.3) |

**Decision.**
- **Default `effect_interval="lk"`.**
  - It is the only interval with coverage ≥ 0.89 in every setting, including the real stimulation (Kang).
  - On null contrasts its width equals the normal interval's (OneK1K interval score 0.024 vs 0.022). Stratified
    is 2.4× too wide there.
  - It makes the fewest false calls under the null.
- **`lka` is the higher-power option.** It calls 2–3× more effects, at coverage 0.85–0.98 and with more false
  calls under the null.
- **`strat` is retired.** It fails on Kang.

**Limits to report:**
- Kang activity coverage is 0.70–0.83. A resting calibration reference doesn't span stimulated activity.
- Kang Hallmark has a false sign rate of about 0.11 among calls, under every interval type. Leakage under
  strong responses shared by all cell types is not fully corrected.
