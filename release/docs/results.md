# Results behind the paper (program2cell / PALM v5)

*Locked 2026-12-02. Every number in the paper comes from this file. Each section names the script and
output file it was recomputed from. Reported method: **PALM v5f**, which is freeze v5 (`estimator="v5"`) with
PALM-lite fractions on every dataset. Held-out benchmark splits 30-39 (scored once), association splits 50-59.*

**Method status.**
- Freeze v5 passed its pre-registered held-out test on 2026-11-17.
- On 2026-12-01 the fraction engine changed from joint NB fits to PALM-lite on four datasets (Kang, Zhang,
  McFarland idasanutlin and trametinib). Three of the four stored joint fits had not converged (Kang had); one engine
  is now used for all datasets.
- This change is declared as post-hoc. It changes the fraction engine, not the estimator. The frozen rows are in
  ST 5 (section 8).

**Reproducibility.**
- With `requirements-lock.txt`, the release repository reproduces the reported v5f run on Kang split 30: max
  difference 5e-11 and identical calls (checked against the development repository's rows).
- An earlier fresh-install check reproduced one frozen held-out run (Kang split 30) to 1.2e-10 with identical calls
  (`comparison_reanalysis_2026-11-26.md` section C).

## 1. Held-out benchmark, 13 datasets (Fig. 2a-c, ED 1, ST 1-2)

Sources: `causal_loop/<ds>__s3?__v5.json` (PALM-lite fractions), `practice/` rows at BH q < 0.1, `paper1_tables.py` →
`docs/tables/paper1/ST1_heldout_per_dataset.csv`.

| PALM v5f | Value |
|---|---|
| Coverage of the 90% interval | mean 0.960; per dataset 0.871 (McFarland trametinib) to 1.000; target ≥ 0.85 met on every dataset, below nominal 0.90 on 2 |
| False calls on unchanged pairs | mean 0.021; worst dataset 0.088 (McFarland trametinib) |
| Power on the known program, own threshold (7 datasets) | 0.650 |
| Responder AUROC | 0.815 (3 datasets with known responders and non-responders) |
| Correlation with the truth | 0.778 |

The other pipelines, called at their own threshold (BH q < 0.1). False calls are means over 13 datasets; power is
the mean over the 7 datasets with a known program. Coverage, AUROC, blood vs cell-line splits and paired power
differences are in `docs/tables/paper1/ST1b_pipelines_summary.txt`:

| Pipeline | False calls | Power |
|---|---|---|
| **PALM v5f** | **0.021** | 0.650 |
| TOAST + ULM | 0.095 | 0.665 |
| TCA + ULM | 0.142 | 0.578 |
| bMIND + ULM | 0.260 | 0.827 |
| NNLS + score + t-test | 0.415 | 0.841 |
| ENIGMA + ULM | 0.508 | 0.913 |
| CIBERSORT + score + t-test | 0.526 | 0.955 |
| InstaPrism + score + t-test | 0.538 | 0.955 |
| Bulk score + t-test | 0.582 | 0.955 |

## 2. Power at a matched false-call rate (Fig. 2b, Supp. Fig. 1)

Source: `matched_fpr.py` → `benchmarks/dev/matched_fpr/summary.txt`. Each pipeline gets an oracle threshold per
dataset that sets its false-call rate to the target. Differences are PALM minus the pipeline, paired over dataset
× split, with 95% CIs.

| Target rate 0.022 | Power | PALM minus it |
|---|---|---|
| **PALM v5f** | **0.678** | |
| CIBERSORT + score | 0.636 | +0.044 [−0.034, +0.125] (tie) |
| bMIND + ULM | 0.541 | +0.157 [+0.066, +0.246] |
| InstaPrism + score | 0.539 | +0.143 [+0.059, +0.228] |
| TOAST + ULM | 0.517 | +0.166 [+0.074, +0.256] |
| NNLS + score | 0.514 | +0.169 [+0.102, +0.241] |
| ENIGMA + ULM | 0.459 | +0.204 [+0.103, +0.305] |
| Bulk score | 0.443 | +0.242 [+0.131, +0.358] |
| TCA + ULM | 0.353 | +0.335 [+0.251, +0.420] |
| BayesPrism + score (5 datasets only) | 0.650 | +0.207 [+0.114, +0.306], paired on its 40 splits (PALM 0.857 there) |

- At a target rate of 0.05, PALM has 0.712 and CIBERSORT + score 0.764: −0.054 [−0.126, +0.024], a tie.
- At 0.10, CIBERSORT + score is ahead: 0.793 vs 0.716, −0.079 [−0.143, −0.015].
- Only PALM reaches a low false-call rate without an oracle.

## 3. Real whole-blood bulk: COMBAT, sepsis vs healthy (Fig. 2d-e)

Sources: `combat_v5.py`, `combat_practice.py summary 30-39`, `combat_story.py` → `benchmarks/dev/combat_story/`.
The data are 125 whole-blood bulk samples, with the truth taken from the same people's single-cell data (49 cell
type × program pairs). Calls are at BH q < 0.1; for PALM, a call is an interval that excludes 0. Values are means
per split over 10 splits.

| Platform-corrected bulk | Calls | On unchanged pairs | Wrong sign | Right-sign calls on true changes ≥ 0.1 |
|---|---|---|---|---|
| **PALM v5** | **1.8** | **0.7** | 0.1 | 1.0 |
| TOAST (6 splits ran) | 3.0 | 2.8 | 0.7 | 0.0 |
| TCA (6 splits ran) | 8.3 | 6.5 | 4.3 | 0.7 |
| ENIGMA | 15.9 | 11.4 | 4.9 | 0.9 |
| bMIND | 23.9 | 18.2 | 8.0 | 1.1 |
| BayesPrism + t-test | 34.9 | 27.6 | 14.1 | 3.3 |
| InstaPrism + t-test | 38.0 | 29.1 | 15.1 | 4.4 |

On raw bulk: PALM 0.8 calls (0.1 on unchanged pairs); InstaPrism + t-test 30.2 (22.1); BayesPrism + t-test 20.0
(14.5); bMIND 19.6 (5 splits); ENIGMA 20.1 (8 splits). TOAST and TCA could not run.

**PALM accuracy on COMBAT.**
- Coverage: 0.933 raw, 0.978 platform-corrected, 0.976 self-offset, 0.971 single-cell pseudo-bulk.
- Within-program r: 0.50 raw, 0.62 platform-corrected.

**The finding.**
- **Interferon.** The other workflows call JAK-STAT up in B, CD14 and CD16 monocytes, CD4 and CD8 T, DC and NK.
  The standard workflow does this in 70–100% of subsets in all 7 types; bMIND calls it up in 5 types and ENIGMA
  in 3 (and down in 2). The single-cell
  truth is −0.03 to +0.03 in every type.
- PALM's estimate is +0.11 to +0.15, and it calls only CD4 T (in 50% of subsets).
- **True changes.** These are in CD14 monocytes: NF-κB −0.27 and TNFα +0.28; DC changes are 0.13–0.27.
  - NF-κB down: called mainly by PALM (50% of subsets); InstaPrism / BayesPrism + t-test 10%, others 0%.
  - TNFα up: called by PALM in 50% of subsets and by InstaPrism / BayesPrism + t-test in 100%.
  - DC changes (NF-κB −0.13, TGF-β +0.13, hypoxia +0.13, TNFα +0.27): PALM calls none. InstaPrism + t-test calls
    DC hypoxia and TNFα in 100% of subsets and NF-κB in 80%; BayesPrism + t-test TNFα 100%, hypoxia 70%; ENIGMA
    TGF-β 80%.
- The standard workflow finds more true changes than PALM (3.3–4.4 vs 1.0 per split), at about 7–8 false calls
  on unchanged pairs for each true one.
- **Caveat.** The subsets overlap in patients, so this shows robustness, not independent replication.

## 4. BayesPrism vs InstaPrism (Supp. Fig. 2)

Sources: `dev_bench.py --competitors bayesprism`, `practice_vs_palm.py`, `matched_fpr.py`, `combat_practice.py`. 50 held-out splits on Kang, McFarland ×2, Tahoe trametinib and Zhang;
same inputs for both.

| | BayesPrism | InstaPrism |
|---|---|---|
| Effect r with the truth | 0.853 | 0.852 |
| Matched-rate power at 0.022 (40 splits) | 0.650 | 0.656 (diff −0.006 [−0.025, +0.013]) |
| t-test workflow: false calls / coverage | 0.646 / 0.358 | 0.636 / 0.355 |
| Their fractions + PALM module: false calls / coverage | 0.026 / 0.957 | 0.027 / 0.959 |
| COMBAT calls per split (platform-corrected bulk) | 34.9 | 38.0 |
| Run time per held-out run (median) | 1279 s | 59 s |

On the same 40 splits, PALM's matched-rate power is 0.857. On both trametinib datasets, BayesPrism and InstaPrism
reach 1.0 and PALM 0.96–0.97.

## 5. Informative non-calls (ED 2; post-hoc)

Source: `noncall_informative.py` → `benchmarks/dev/noncall/summary.txt`. These are dataset means over 13 datasets.
- 90.5% of pairs are non-calls.
- **Margin 0.2.** 75.4% of non-calls have an interval inside ±0.2, so they rule out a change of 0.2 or more. Of
  these, 0.2% had a true change of 0.2 or more. Of the true changes PALM misses (|β| ≥ 0.1), 57.8% come back
  "undetermined".
- **Margin 0.1.** 37.0% of non-calls rule out a change, 1.7% of those are wrong, and 82.2% of missed changes are
  "undetermined".
- Kang is the exception: only 15% of its non-calls rule out a change of 0.2 or more.

## 6. Association section (ED 3, Supp. Note 6)

Source: `docs/tables/paper1/ST2_association_heldout.txt`. Held-out splits 50-59; the decision rule was written
beforehand. PALM unmixing is compared with the standard workflow (InstaPrism + correlation). Intervals are
90% two-stage bootstrap CIs (splits, then pairs), as pre-registered.

| Row | False calls, PALM minus standard | AUROC | Result |
|---|---|---|---|
| Pooled, 3 primary rows | −0.540 [−0.591, −0.489] | +0.039 [+0.001, +0.077] | H1 and H2 pass |

- PALM's own false-call rate is 0.12–0.19 on the 3 primary rows (0.12–0.20 on all 5), which is above 0.10. Say "reduces", not "controls".
- Power is lower than the standard workflow's: −0.266 [−0.322, −0.212].
- On COMBAT single-cell pseudo-bulk, a further row, H2 fails (AUROC −0.166).

## 7. Fraction accuracy (ST 3)

Source: `fraction_accuracy.py` → `benchmarks/dev/fraction_accuracy/summary.txt`. Error is measured against the
truth's read fractions on held-out splits 30-39.

| Dataset group | PALM-lite | InstaPrism | CIBERSORT | NNLS |
|---|---|---|---|---|
| Cell lines (6): RMSE | 0.014–0.026 | 0.010–0.025 | 0.017–0.031 | 0.023–0.053 |
| Kang: RMSE / per-type r | **0.047** / **0.66** | 0.053 / 0.61 | 0.073 / 0.51 | 0.102 / 0.43 |
| Zhang: RMSE / per-type r | **0.049** / **0.94** | 0.088 / 0.83 | 0.090 / 0.85 | 0.091 / 0.84 |
| Parse (5): RMSE | 0.110–0.160 | 0.087–0.122 | 0.089–0.123 | 0.128–0.159 |
| Mean over 13: RMSE / per-type r | 0.070 / 0.847 | 0.060 / 0.851 | 0.064 / 0.825 | 0.086 / 0.753 |

- PALM-lite has the lowest RMSE on 3 of 13 datasets (Kang, Zhang, Tahoe gemcitabine), InstaPrism on 7 and
  CIBERSORT on 3. PALM-lite is clearly worse on Parse (whole-PBMC cytokine data).
- Claim for the paper: PALM-lite fractions are comparable to standard deconvolution, not more accurate. The effect
  intervals stay calibrated because stages C and D measure the error that PALM-lite's own fractions cause.
- The earlier claim that the joint fit was most accurate on 11 of 13 datasets is withdrawn; it is not the
  reported engine.
- BayesPrism ran on 5 datasets only (RMSE 0.011–0.103), so its mean is not comparable with the others.

## 8. Joint fractions vs PALM-lite (ST 5; transparency for the post-hoc change)

Source: `paper1_tables.py` → `docs/tables/paper1/ST5_joint_vs_v5f.txt` (needs the frozen joint rows from the development repository). Kang, Zhang and McFarland ×2; 40
dataset-splits.

| Lite minus joint | Mean [95% CI] |
|---|---|
| Coverage | −0.022 [−0.036, −0.009] |
| False calls | −0.002 [−0.013, +0.008] |
| Power, own threshold | +0.042 [−0.008, +0.092] (n = 30) |
| AUROC | +0.044 [+0.000, +0.111] (n = 10) |
| Correlation with the truth | −0.032 [−0.058, −0.007] |

- Matched-rate power at 0.022: Kang 0.675 → 0.650, McFarland idasanutlin 0.75 → 0.85, McFarland trametinib
  0.90 → 0.96.
- Maximum R-hat of the stored joint fits over all parameters: McFarland idasanutlin 6e10, trametinib 1e8, Zhang 2.08
  (486 divergences), Kang 1.01 (converged). Fraction split R-hat median 1.00 in all four. Kang moved to PALM-lite so
  that one engine is used for all datasets.

## 9. Run time (ST 4)

Source: `runtime_scaling.py` → `docs/tables/paper1/ST4_runtime.txt`. Wall clock, 4 threads, one laptop CPU;
cohorts resampled from Kang.

| N samples | 50 | 150 | 300 | 1000 |
|---|---|---|---|---|
| **PALM v5f** (whole pipeline) | 148 s | 405 s | 881 s | 2562 s (43 min) |
| PALM joint NB fit (optional, not reported) | 931 s | 3781 s | 8638 s | 40373 s (11 h) |
| TOAST / TCA | 8 / 6 s | 7 / 6 s | 9 / 8 s | 12 / 10 s |
| bMIND / ENIGMA | 37 / 20 s | 78 / 80 s | 166 / 180 s | 521 / 220 s |

PALM v5f takes about 2.5 s per sample. Per held-out run (median): InstaPrism 59 s, CIBERSORT 13 s, BayesPrism 1279 s.

## 10. PTB application (Supp. Fig. 3)

Sources: `run_ptb.py`, `ptb_spike.py`.
- **Design.** In-house pulmonary TB whole blood: multidrug-resistant (MDR) vs drug-sensitive (DS) TB, 148 vs 148
  (run 1), batch as a covariate, 5 innate Reactome programs, 8 cell types (COMBAT PBMC reference + neutrophils).
- **Result: no calls at level 0.90.** No program differs between MDR and DS in bulk either (BH). PALM's type I
  interferon (IFN-I) point estimates are negative in all 8 types (−0.03 to −0.14), matching the nominal bulk decrease (−5%, p 0.08).
- **What the design can resolve (spike-in).**
  - A +0.3 IFN-γ shift planted in the MDR samples is recovered and called in neutrophils (+0.32 [+0.20, +0.45])
    and CD14 monocytes (+0.36 [+0.23, +0.49]).
  - The same shift in B, T, NK, DC or CD16 monocytes is not resolvable.
  - There are no wrong-sign calls and no calls on 52 near-zero planted pairs. In one spike-in, a strong neutrophil
    shift leaked into 3 calls in other types (CD8 T, CD14 monocytes, DC).
- **Reading.** The null is informative for neutrophils and CD14 monocytes: no difference of the planted size (+0.3
  IFN-γ) between MDR and DS; other programs were not planted.
- **Lowering the level adds little power** (reruns of frozen v5 with joint fractions, 2026-11-25; v5f was not
  rerun at lower levels).
  - At 0.80 there are still 0 calls on PTB, and held-out power gains only +0.02 (+0.055 at 0.67).
  - False calls rise from 0.022 to 0.035 at 0.80 and 0.059 at 0.67, and at 0.80 the worst known-answer dataset breaks the
    safety rule (false calls ≤ 0.10).
  - The level stays at 0.90.

## 11. Failed runs (Supp. note 3)

Held-out failures: ENIGMA 18/130, bMIND 3, TOAST 3, TCA 1, PALM 0.

On COMBAT:
- TOAST and TCA fail on raw bulk in every split and on 4 of 10 platform-corrected splits.
- bMIND fails on 5 raw splits and ENIGMA on 2.
- PALM, InstaPrism and BayesPrism ran on every split.

## 12. What PALM's calls are (post-hoc, 2026-12-02)

Source: `call_outcomes.py` → `benchmarks/dev/call_outcomes/summary.txt`. Held-out splits 30-39, 13 datasets, 130
dataset-splits, 6,370 type × program pairs.
- 9.5% of pairs are called (4.4% up, 5.1% down; dataset means).
- 579 calls in total. **0 calls have the wrong sign** (sign opposite to a true change of |β| ≥ 0.05).
- 356 calls (61.5%) are right-sign calls on a true change of |β| ≥ 0.1. The other 223 sit on pairs with |β| < 0.1,
  mostly small real changes (the false-call rate on unchanged pairs, |β| < 0.05, is section 1's 0.021).
- 48.2% of true changes of |β| ≥ 0.1 are called (356 of 738).
