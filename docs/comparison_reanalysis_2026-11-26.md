# Completing the comparison and re-analysing published claims (2026-11-26)

Requested by the user after the journal discussion (re-analysis of published claims; complete the comparison).
The frozen method (v5) is unchanged; everything here is evaluation.

## A. Completing the comparison

New wrappers (`program2cell.compare.bmind`, `.enigma`; R in `compare/R/run_csde.R`), same route as TOAST/TCA:
NNLS fractions on the modelled genes -> per-type gene log fold changes -> program effects
(`effects_from_logfc`) and per-type ULM p-values (`practice_vs_palm.ulm_p`), calls at p < 0.1 and BH q < 0.1.

| Method | Reference | Status |
|---|---|---|
| bMIND (Wang et al. 2021, randel/MIND 0.3.3) | reference profiles as prior mean, default prior covariance diag(0.5); sample-level CTS estimates, treated - control | running on held-out 30-39 (McFarland ida/tram, Kang, Zhang) and COMBAT |
| ENIGMA (Wang et al. 2023, WWXkenmo/ENIGMA 0.1.5) | trace-norm model, aggregated reference | running, same datasets |
| BLADE (Andrade Barbosa et al. 2021) | wrapper existed, never run | **did not finish one split (Kang s30, small grid) in 3 h**; stopped at the cap. Not feasible for 40+ runs; state runtime as the reason |
| CIBERSORTx high-resolution | needs Docker and a licence token | **not possible on this machine** (no Docker); state as a limitation or run elsewhere |

Script: `scripts/experiments/heldout_v5_csde2.sh` (METHODS, DS, LANE).

### A1. Held-out 30-39, the 4 datasets with TOAST/TCA (McFarland idasanutlin, trametinib, Kang, Zhang)

BH q < 0.1; dataset means of split means; power = known-program pairs with true change >= 0.1 called with the
right sign (3 datasets; Zhang has no known program). PALM = freeze v5.

| Pipeline | Runs | Null-call rate | Power | PALM minus it: null calls [95% CI] | power |
|---|---|---|---|---|---|
| **PALM (v5)** | 40 | **0.041** | 0.75 | | |
| TOAST + ULM | 40 | 0.121 | 0.97 | −0.079 [−0.116, −0.045] | −0.217 [−0.317, −0.117] |
| bMIND + ULM | 37 | 0.220 | 1.00 | −0.188 [−0.236, −0.142] | −0.222 [−0.315, −0.139] |
| TCA + ULM | 40 | 0.246 | 0.87 | −0.204 [−0.248, −0.160] | −0.117 [−0.183, −0.058] |
| ENIGMA + ULM | 38 | 0.513 | 1.00 | −0.482 [−0.583, −0.386] | −0.268 [−0.366, −0.170] |

Per dataset, null-call rate: Kang PALM 0 / TOAST 0.09 / TCA 0.17 / bMIND 0 / ENIGMA 0.95; McFarland idasanutlin
0.055 / 0.10 / 0.27 / 0.27 / 0.22; trametinib 0.074 / 0.07 / 0.24 / 0.26 / 0.37; Zhang 0.037 / 0.22 / 0.30 / 0.35 /
0.50. Failed runs (no output): bMIND 3, ENIGMA 2.
PALM makes fewer null calls than every tool, at lower power (the tools call nearly all pairs of the known program).

### A2. Held-out 30-39, all 13 datasets (extension run 2026-11-26/27, `heldout_v5_csde3_queue.sh`)

BH q < 0.1; dataset means; power over datasets with a known program; responder AUROC on the known program.

| Pipeline | Runs | Null-call rate | cell lines | PBMC | Worst dataset | Power | AUROC |
|---|---|---|---|---|---|---|---|
| **PALM (v5)** | 130 | **0.022** | 0.035 | 0.010 | **0.074** | 0.63 | **0.80** |
| TOAST + ULM | 127 | 0.095 | 0.077 | 0.111 | 0.224 | 0.67 | 0.76 |
| TCA + ULM | 129 | 0.142 | 0.156 | 0.129 | 0.298 | 0.58 | 0.65 |
| bMIND + ULM | 127 | 0.260 | 0.285 | 0.239 | 0.494 | 0.83 | 0.48 |
| ENIGMA + ULM | 112 | 0.508 | 0.470 | 0.542 | 0.954 | 0.91 | 0.40 |

PALM minus each tool, paired over dataset x split [95% bootstrap CI]:

| vs | Null calls | Power | AUROC |
|---|---|---|---|
| TOAST | −0.074 [−0.092, −0.058] | −0.033 [−0.123, +0.056] | +0.044 [−0.015, +0.102] |
| TCA | −0.121 [−0.144, −0.099] | +0.060 [−0.017, +0.143] | +0.152 [+0.074, +0.235] |
| bMIND | −0.243 [−0.270, −0.216] | −0.186 [−0.268, −0.108] | +0.317 [+0.233, +0.406] |
| ENIGMA | −0.493 [−0.531, −0.457] | −0.297 [−0.381, −0.217] | +0.400 [+0.311, +0.487] |

- **PALM makes fewer false calls than every cell-type-specific DE tool, on every comparison** (4-23x fewer).
- **Against the two most-used tools (TOAST, TCA) PALM's power is not lower** (CIs include 0) and its responder
  ranking is as good or better; bMIND and ENIGMA reach higher power only by calling most pairs (their AUROC is
  near or below chance: 0.48, 0.40).
- PALM's worst dataset (0.074) is below every tool's mean except TOAST's; no tool besides PALM keeps every
  dataset at or under 0.10 null calls.
- Failed runs (no output): ENIGMA 18 of 130 (solver NaN), bMIND 3, TOAST 3, TCA 1. PALM 0.
- Post-hoc evaluation on splits already used for the v5 decision; method unchanged.

## B. Re-analysis of published claims

### B0. Literature search (agent, PubMed + web, 2026-11-26)

Explicit "pathway X changes in cell type Y" claims from deconvolved bulk blood with public data are rare. The one
clean TB example: Devlin et al. 2020 J Immunol (PMID 32350082): CIBERSORT with cytokine-stimulated myeloid
signatures on public TB blood cohorts; "the IFN-beta-specific neutrophil signature was reduced in tuberculosis
patients with active disease, whereas the shared response to IFN-gamma and IFN-beta in neutrophils was increased."
Others fail a criterion (Leite 2024 sepsis: fraction-to-bulk association; Akthar 2023 SLE CIBERSORTx HiRes: data
not public; Dunwoodie 2025, Theobald 2025: small n or claims from scRNA).
Known-answer real datasets: Berry 2010 GSE19444 whole blood + GSE19443 sorted cells (same platform); GSE60424
(RNA-seq whole blood + 6 sorted subsets; 3-4 per group, too small); COMBAT (in hand).

### B1. Berry 2010 (TB vs healthy, whole blood with sorted-cell truth)

`scripts/experiments/berry_known_answer.py`; results/berry/immune_reactome_innate5/. Whole blood GSE19444 (active TB
21 vs control 12; Illumina HT-12 V3), truth from GSE19443 sorted neutrophils, monocytes, CD4+, CD8+ (7 vs 4 each),
projected on the same programs as PALM's effects, 90% bootstrap intervals. 20 pairs: 9 truth-positive (all
increases: IFN-I and IFN-gamma in neutrophils and monocytes, TLR, TNF in monocytes and CD4), 7 truth-null.

| Method | Rule | Right-sign calls (of 9) | Calls on truth-null (of 7) | Wrong-sign calls | All calls | Spearman with truth |
|---|---|---|---|---|---|---|
| PALM v5 | 90% interval | 0 | 0 | 0 | 0 | −0.04 (coverage 1.00) |
| TOAST | BH 0.1 | 3 | 3 | 0 | 8 | 0.47 |
| TCA | BH 0.1 | 1 | 1 | 2 | 6 | −0.07 |
| bMIND | BH 0.1 | 7 | 4 | 0 | 13 | 0.57 |
| ENIGMA | BH 0.1 | 5 | 1 | 0 | 7 | 0.50 |

**Not a valid test of cell-type attribution for any reference-based method.** The single-cell (COMBAT) reference
does not transfer to Illumina arrays: PALM-lite fractions put DC at 21-32%, NK 20-23% and CD4 T at 0.5%; NNLS
fractions (used by all practice methods) DC 11%, CD4 T 1%. Both are far from whole-blood composition. Practice
methods still score right-sign calls because the truth is an increase in almost every type (IFN up in
neutrophils, monocytes and CD4): spreading the bulk IFN increase over all types gets the signs right without
localising it. PALM, with the same wrong reference, abstains (no calls, every interval covers the truth). Its
point estimates move the IFN shift to T cells (CD4 IFNI +0.29) and away from monocytes (−0.27): wrong, but not
called.
What it shows: (i) PALM fails safe under a broken reference (no false or wrong-sign calls; practice: 1-4 truth-null
calls and TCA 2 wrong-sign calls); (ii) a limitation to state: PALM needs a reference on a comparable platform
(RNA-seq); arrays need an array reference. Sorted-cell truth also shows the TB IFN signature is not neutrophil-only
(monocytes IFN-gamma +0.28, CD4 IFN-gamma +0.14), which nuances Berry's "neutrophil-driven" reading.

### B2. COMBAT real bulk: PALM vs cell-type-specific DE tools (real known answer, RNA-seq)

`scripts/experiments/combat_practice.py`; benchmarks/dev/combat_practice/. Same benchmark, bulks and single-cell
truth as combat_v5.py: sepsis vs healthy volunteers, whole-blood bulk from the same people as the PBMC single-cell
truth, held-out splits 30-39, 7 types x 7 PROGENy programs = 49 pairs. Practice tools on NNLS fractions, BH q < 0.1
(per-split means; "null" = calls on pairs with |true change| < 0.05).

| Bulk | Method | Runs | Calls | Null calls | Wrong sign | Right-sign calls on |truth| >= 0.1 | Within-program r |
|---|---|---|---|---|---|---|---|
| raw | **PALM v5** | 10 | 0.8 | **0.1** | 0.3 | 0.4 | 0.50 |
| raw | ENIGMA | 8 | 20.1 | 15.9 | 8.1 | 0.6 | 0.04 |
| raw | bMIND | 5 | 19.6 | 12.6 | 6.0 | 2.0 | −0.33 |
| raw | InstaPrism + t-test | 10 | 30.2 | 22.1 | 17.0 | 2.6 | −0.10 |
| raw | BayesPrism + t-test | 10 | 20.0 | 14.5 | 11.7 | 2.5 | −0.10 |
| platform offset | **PALM v5** | 10 | 1.8 | **0.7** | 0.1 | 1.0 | 0.62 |
| platform offset | TOAST | 6 | 3.0 | 2.8 | 0.7 | 0.0 | −0.03 |
| platform offset | TCA | 6 | 8.3 | 6.5 | 4.3 | 0.7 | 0.00 |
| platform offset | bMIND | 10 | 23.9 | 18.2 | 8.0 | 1.1 | 0.19 |
| platform offset | ENIGMA | 10 | 15.9 | 11.4 | 4.9 | 0.9 | 0.34 |
| platform offset | InstaPrism + t-test | 10 | 38.0 | 29.1 | 15.1 | 4.4 | 0.12 |
| platform offset | BayesPrism + t-test | 10 | 34.9 | 27.6 | 14.1 | 3.3 | 0.09 |

- On real whole blood, every cell-type-specific DE tool makes many more false calls than true ones: 3-24 calls per
  split, most on unchanged pairs (TOAST 2.8 of 3.0; bMIND 18.2 of 23.9) and up to 8 with the wrong sign. PALM
  makes 1-2 calls, 0.1-0.7 of them on unchanged pairs, and its estimates track the truth best (within-program r
  0.50-0.62 vs −0.33 to 0.34).
- No method finds many true changes on real bulk (right-sign calls on true changes >= 0.1: 0-2 per split); the
  practice tools' extra calls are almost all false.
- Standard workflow (added 2026-12-01): deconvolve, then a Welch t-test on per-sample cell-type activity
  (InstaPrism, and BayesPrism with identical inputs). It calls 20-38 of the 49 pairs per split, 15-29 of them on
  unchanged pairs and 12-17 with the wrong sign. It also catches the most true changes (2.5-4.4 per split vs PALM
  0.4-1.0), but at roughly 7-8 false calls on unchanged pairs per true one. BayesPrism and InstaPrism agree closely (same model).
- Recurrent false finding (`combat_story.py`, called in >= half the splits): JAK-STAT (interferon) up in B, CD14/
  CD16 monocytes, CD4/CD8 T, DC and NK by InstaPrism/BayesPrism + t-test (70-100% of splits), bMIND, ENIGMA and
  TOAST, while the same-patient single-cell truth is ~0.02 in every type. PALM's estimate is also +0.11 to +0.15,
  but its intervals call it only in CD4 T (50% of offset splits). PALM's two recurrent true calls are CD14
  monocyte NF-kB down and TNFa up (true −0.27 / +0.28). Splits overlap in patients: robustness, not replication.
- Failures: TOAST and TCA fail on raw bulk in every split (NNLS fractions put some types at a constant 0; TOAST
  "Coef should be a valid phenotype", TCA non-positive-definite QP) even with fractions floored at 0.001, and on
  4 of 10 offset splits; bMIND fails on 5 raw splits (MIND prior dimension error), ENIGMA on 2 (solver NaN).
  PALM ran on every split.

## C. Reproducibility check (2026-11-30)

I installed the package from a fresh clone into a new Python 3.12 environment with `requirements-lock.txt`,
then reran Kang split 30 with v5:

- Effects match the stored held-out results to 8e-11, and interval ends to 1.2e-10.
- The calls are identical.

With unpinned current versions (pandas 2.3, numpy 2.4, jax 0.10):

- Effects differ by up to 0.014 and interval ends by up to 0.10, and some calls flip.
- The paper's numbers therefore need the lock file. The README says so.

The clean install also turned up two bugs, both fixed in 478ad9d:

- Under pandas 2.x, categorical `groupby` gave NaN reference profiles. It now uses `observed=True` and has a
  regression test.
- The tutorial notebook read stale keys.

Tests in the clean environment: 90 passed, 3 skipped.

## D. Power at a matched false-call rate (2026-11-30, post-hoc)

`scripts/experiments/matched_fpr.py`; benchmarks/dev/matched_fpr/. Held-out splits 30-39, all 13 datasets, no refits.

The question is whether the other pipelines' higher power only reflects their looser thresholds. Every
pipeline, PALM included, gets an **oracle threshold** chosen from the truth: per dataset, the threshold that
gives the target null-call rate (pooled over splits).

- Ranking statistic: −log10 p of the pipeline's own test (t-test on per-type activity, or ULM of the gene log
  fold changes). For PALM it is |effect| over the distance to the interval bound on the side of 0, so a value
  above 1 is exactly PALM's call.
- Power is right-sign calls on known-program pairs with |true change| ≥ 0.1, over the 7 datasets with a known
  program.
- Check: at their own thresholds, the recomputed calls match the stored calls on all 130 splits, for PALM and
  for the other tools.
- A user cannot set an oracle threshold, so this setup favours badly calibrated pipelines. It measures only
  how well a pipeline's statistic ranks real changes above null ones.

Power, and PALM minus each pipeline [95% bootstrap CI over dataset × split]:

| Pipeline | at 0.022 (PALM's own rate) | | at 0.05 | | at 0.10 | |
|---|---|---|---|---|---|---|
| **PALM (v5)** | **0.66** | | 0.70 | | 0.71 | |
| InstaPrism + score | 0.54 | +0.12 [+0.04, +0.21] | 0.65 | +0.05 [−0.03, +0.13] | 0.74 | −0.02 [−0.10, +0.06] |
| CIBERSORT + score | 0.64 | +0.02 [−0.06, +0.11] | 0.76 | −0.07 [−0.14, +0.01] | 0.79 | **−0.08 [−0.15, −0.02]** |
| NNLS + score | 0.51 | +0.15 [+0.08, +0.22] | 0.61 | +0.10 [+0.03, +0.18] | 0.71 | +0.01 [−0.08, +0.08] |
| Bulk score | 0.44 | +0.22 [+0.11, +0.34] | 0.59 | +0.12 [+0.03, +0.22] | 0.66 | +0.06 [−0.02, +0.15] |
| TOAST + ULM | 0.52 | +0.15 [+0.06, +0.24] | 0.62 | +0.09 [+0.01, +0.17] | 0.72 | −0.00 [−0.09, +0.09] |
| TCA + ULM | 0.35 | +0.32 [+0.23, +0.40] | 0.42 | +0.29 [+0.22, +0.36] | 0.55 | +0.17 [+0.10, +0.25] |
| bMIND + ULM | 0.54 | +0.13 [+0.04, +0.22] | 0.67 | +0.05 [−0.02, +0.12] | 0.72 | +0.01 [−0.07, +0.08] |
| ENIGMA + ULM | 0.46 | +0.19 [+0.10, +0.27] | 0.57 | +0.12 [+0.05, +0.19] | 0.68 | +0.03 [−0.06, +0.11] |

What it shows:

- **At PALM's own false-call rate (0.022), PALM has the highest power.** It beats 7 of the 8 pipelines by
  0.12–0.32. It ties with CIBERSORT + score (+0.02, CI includes 0).
- The other pipelines' high power at their usual thresholds (0.85–0.96) comes from calling null pairs at
  0.10–0.58. When thresholds are matched, the advantage is gone.
- PALM's lead narrows as the allowed false-call rate rises. At 0.10 most pipelines tie with PALM, and
  CIBERSORT + score is ahead (−0.08 [−0.15, −0.02]). TCA is behind PALM at every rate.
- The result also needs the oracle. Without it no other pipeline lands at a low false-call rate, because
  their own thresholds give 0.10–0.58. PALM reaches 0.022 with its calibrated interval and no tuning.
- Wording for the paper: "at a matched false-call rate PALM's power is as high as or higher than every
  alternative's, and PALM reaches that rate without an oracle threshold". Do not write "higher than all".
