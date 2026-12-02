# Paper 1 writing plan: Nature Methods Brief Communication

*Written 2026-11-23, updated 2026-11-30 (main vs supplementary split) and 2026-12-01 (v5f, COMBAT story, BayesPrism,
informative non-calls). Method: freeze v5 (`method_spec.md` "Method freeze v5"), held-out splits 30-39 passed.
**Reported form: "v5f" = v5 with PALM-lite fractions on every dataset** (2026-12-01, user rule "only the
best-performing approach"; `runtime_convergence_2026-12-01.md` section 3). The estimator is unchanged; only the
fraction engine of four datasets changed, declared post-hoc.*

## 1. Format (verify first)

The Nature Methods guidelines page needs a login, so these limits are from public snippets and memory. **Task 0
is to check them against the current author guide** (content types, formatting, reporting summary, software
policy):

| Item | Planned limit (to verify) |
|---|---|
| Scope | "concise report of ... practical tweaks to an existing method or tool, software platforms, resources of broad interest, and technical critiques of widely used methodologies" |
| Main text | short; plan for ~1,500 words and treat 3,000 as the ceiling; no section headings |
| Abstract | ~70 words, unreferenced (to verify) |
| Display items | 2 (up to 3 with editorial discretion) |
| References | to verify (plan for ~20-30 in main text; Methods references extra) |
| Methods | Online Methods with subheadings; where the detail goes |
| Extended Data | figures and tables for benchmark breadth (count to verify) |
| Also required | Code Availability (versioned DOI, licence; "on request" not accepted), Data Availability, Reporting Summary, software summary; reviewers may install the package |

The Brief Communication fits two of the listed scopes at once: a **technical critique of a widely used
methodology** (deconvolve, score a pathway per cell type, test) and a **practical tool** that fixes it.

## 2. The one message

> Per-cell-type pathway effects from bulk RNA-seq, as usually computed, call changes in roughly half of cell
> types that did not change. program2cell (PALM) splits a bulk program change into cell types with calibrated
> intervals, and on held-out known-answer data its calls are right at the nominal rate.

Everything that does not serve this message goes to Extended Data, Supplementary or Paper 2.

Title candidates:
- "Calibrated cell-type program effects from bulk RNA-seq"
- "Bulk RNA-seq pathway analysis per cell type needs calibration"
- "Which cell types change a pathway? Calibrated answers from bulk RNA-seq"

## 3. Main-text story (~1,500 words, 5 paragraphs)

1. **Problem.** Bulk cohorts ask which cells change which programs. The common answer (deconvolution, per-type
   score, t-test) has never been checked against a truth. Bulk change = composition change + cells changed, and
   deconvolution leaks one type's change into the others.
2. **Method in one paragraph.** Fractions (any source) -> reallocation of program activity to cell types ->
   calibration on reference donors -> effects split into composition and intrinsic parts, each with an interval
   widened for leakage by a design-matched simulation. Model as a cut (modular) Bayesian model
   (`methods_cut_model.md`).
3. **Known-answer benchmark and the critique.** 13 datasets with exact per-type truth (McFarland MIX-Seq,
   Tahoe-100M, Kang IFN-beta, Parse cytokines, Zhang paclitaxel), split by donor; development and held-out splits
   kept apart; pre-registered decision rules. Current practice: null-call rates near 0.5; PALM at the nominal
   rate with higher responder AUROC.
4. **Real bulk: the COMBAT finding (headline of Fig. 2, rewritten 2026-12-01).** Sepsis vs healthy, whole-blood
   bulk with single-cell truth from the same people. Cell-type-specific methods report a JAK-STAT (interferon)
   increase in nearly every circulating immune cell type (InstaPrism / BayesPrism + t-test: all 7 types in 70-100%
   of patient subsets; bMIND 5 types, ENIGMA 3, TOAST 3 at 50%), while the single-cell data show no JAK-STAT change
   in any of them (true change −0.03 to +0.03). The bulk interferon signal is real but cannot be placed in PBMC
   types. PALM's estimate picks it up too (+0.11 to +0.15) but its intervals do not call it (exception: CD4 T in
   half the subsets, stated).
   The true changes are in monocytes: CD14 monocyte NF-kB down (-0.27) and TNFa up (+0.28), the known sepsis
   monocyte reprogramming; PALM calls both in half the subsets on platform-corrected bulk. TNFa up is also found
   by the standard workflow (InstaPrism / BayesPrism + t-test, every subset); NF-kB down mainly by PALM (others 0-10%).
   DC changes (0.13-0.27): PALM calls none; InstaPrism + t-test calls most (80-100% of subsets), stated.
   The standard workflow (InstaPrism or BayesPrism + t-test) does the same: JAK-STAT up in all 7 types in 70-100%
   of subsets, 35-38 calls per subset on platform-corrected bulk, 28-29 of them on unchanged pairs; it also
   finds more true changes than PALM (3.3-4.4 vs 1.0 per subset), stated. Subsets overlap in
   patients: "called in X% of subsets" is robustness, not independent replication. Script `combat_story.py`.
   The idasanutlin / TP53 case stays as the worked example (only TP53 wild-type lines respond).
5. **Limits and use.** What bulk cannot identify (attenuation ceiling, missing types, resting reference),
   conservative intervals in PBMC, when to use it. Non-calls are informative: in 75% of them the interval rules
   out a change of 0.2 or more (wrong in 0.2%), and most missed true changes come back as "undetermined", not
   "no change" (`noncall_informative.py`, post-hoc). Run time ~2.5 s per sample (43 min for 1,000 samples).

## 4. What goes where (decided 2026-11-30)

Rule (user, 2026-11-30): **the metrics PALM does well on go in the main paper; everything else goes to Extended
Data or Supplementary, stated plainly.** Nothing is dropped: every weaker result is in the supplement and cited
from the main text in one clause.

### 4.1 Main text and main figures

| Metric | Number for the text | Where |
|---|---|---|
| False calls on unchanged pairs, 13 datasets, PALM vs 8 pipelines | PALM 0.021 (v5f; frozen joint rows 0.022); TOAST 0.095, TCA 0.14, bMIND 0.26, NNLS 0.42, CIBERSORT 0.53, InstaPrism 0.54, ENIGMA 0.51, bulk score 0.58 | Fig. 2a |
| Power at a matched false-call rate (0.022, oracle threshold for every pipeline) | PALM 0.68 (v5f), highest; CIBERSORT 0.64 (tie, +0.04 [−0.03, +0.13]); others 0.35–0.54 (PALM +0.14 to +0.34); BayesPrism 0.65 on its 5 datasets, PALM +0.21 [+0.11, +0.31] | Fig. 2b |
| Coverage of the 90% interval, per dataset | 0.871–1.000, mean 0.960 (v5f; current practice t-test intervals 0.26–0.42) | Fig. 2c |
| Real whole-blood bulk (COMBAT): the interferon finding | InstaPrism/BayesPrism + t-test call JAK-STAT up in all 7 PBMC types (bMIND 5, ENIGMA 3), truth −0.03 to +0.03; PALM calls only CD4 T, in 50% of subsets; CD14 monocyte NF-kB down called mainly by PALM (50% vs 10% for InstaPrism/BayesPrism + t-test; TNFa up also by them, 100%); calls per split PALM 1.8 (0.7 on unchanged pairs) vs TOAST 3.0, TCA 8.3, ENIGMA 15.9, bMIND 23.9, BayesPrism + t-test 34.9, InstaPrism + t-test 38.0 | Fig. 2d–e (headline; e = per-pair dot matrix: interferon calls in every type vs CD14 monocyte changes) |
| Informative non-calls | 75% of non-calls rule out a change ≥ 0.2 (0.2% wrong) | one sentence; ED 6 |
| Responder ranking (AUROC on the known program) | PALM 0.815 (v5f), highest of the 8 pipelines run on all 13 datasets (InstaPrism 0.78, TCA 0.65, bMIND 0.48, ENIGMA 0.40) | text |
| Association with a sample variable (held-out 50-59) | false associations 0.66–0.75 (InstaPrism + correlation) -> 0.12–0.19 (3 primary rows; 0.12–0.20 on all 5), ranking kept; both pre-registered rules pass | one sentence, ED 4 |
| Fraction accuracy | PALM-lite comparable to InstaPrism/CIBERSORT (best on 3/13; mean RMSE 0.070 vs 0.060); joint-fit claim dropped | one clause, ST 3 |
| Held-out protocol | method frozen before held-out splits; decision rules pre-registered; v4 failed and was not adopted | text + Methods |

### 4.2 Extended Data and Supplementary

| Item | Content | Why not main |
|---|---|---|
| ED 1 | false-call rate per dataset × pipeline (heatmap) | breadth |
| ED 2 | PTB spike-in: what a 148 vs 148 whole-blood design can resolve (neutrophils, CD14 monocytes only) | application limit |
| ED 3 | power: (a) at each pipeline's own threshold (PALM 0.65 vs 0.84–0.96 for score pipelines); (b, c) at matched rates 0.05 and 0.10 (lead narrows; CIBERSORT + score ahead at 0.10, 0.79 vs 0.72) | PALM not best |
| ED 4 | association section: false-call rate per arm, per split, 5 rows | BC display limit |
| ST 1 | full held-out table per dataset (coverage, false calls, power, AUROC, r) | breadth |
| ST 2 | association: absolute numbers (PALM false-call rate 0.12–0.20, above 0.1; coverage 0.76–0.87; power −0.27 pooled; sc pseudo-bulk row fails H2) | weaker |
| ST 3 | fraction accuracy per dataset: PALM-lite lowest error on 3/13 (Kang, Zhang, Tahoe gem), InstaPrism 7, CIBERSORT 3; mean RMSE 0.070 vs InstaPrism 0.060; claim = comparable, not better | mixed |
| ST 4 | runtime and scaling: PALM v5f 148 / 405 / 881 / 2562 s at N = 50 / 150 / 300 / 1000 (~2.5 s per sample); TOAST/TCA ~10 s; bMIND/ENIGMA 4–9 min at N = 1000; InstaPrism ~1 min; BayesPrism median 21 min per held-out run (4 cores; ~22x InstaPrism), CIBERSORT 13 s | supporting |
| ST 5 | v5 with joint fractions vs v5f on Kang, Zhang, McFarland (the frozen rows; post-hoc engine change) | transparency |
| ED 5 | BayesPrism vs InstaPrism (same model; 50 held-out splits + COMBAT): effect r 0.853 vs 0.852, matched-rate power 0.65 vs 0.66, COMBAT 34.9 vs 38.0 calls; t-test false calls 0.65 vs 0.64, with the PALM module 0.026 vs 0.027; interchangeable (`benchmarks/dev/bayesprism_ed5.txt`) | reviewer pre-emption |
| ED 6 | informative non-calls per dataset (share of non-calls ruling out a change ≥ 0.2; wrong 0-2.1%) | supporting |
| Supp. note 1 | Berry 2010 microarray: reference does not transfer, every method fails; PALM makes no false calls | negative |
| Supp. note 2 | PTB sensitivity: lower levels add little power (+0.02 at 0.80), raise false calls (frozen v5 reruns) | negative |
| Supp. note 3 | reproducibility: lock file reproduces to 1e-10; failed competitor runs listed (ENIGMA 18/130, bMIND 3, TOAST 3, TCA 1, PALM 0) | supporting |
| Methods | v5 pipeline; cut-model framing; matched-rate analysis (post-hoc, oracle) | |

Figures: `docs/figures/paper1/` (`paper1_figures.py`): fig2_heldout, ed1_false_calls_per_dataset,
ed2_ptb_spike_in, ed3_power, ed4_association. Fig. 1 (problem and method schematic) still to draw.

## 5. Evidence map (updated 2026-12-01)

| Claim | Evidence | Status |
|---|---|---|
| Current practice over-calls | held-out 30-39, 13 datasets, 8 pipelines (`heldout_v5_results.md`, `comparison_reanalysis_2026-11-26.md` A2) | done |
| PALM calibrated, held out | v5 held-out 30-39 passed S1-S3 | done |
| Lower false calls is not just a stricter cutoff | matched false-call rate (`comparison_reanalysis` D, `matched_fpr.py`) | done (post-hoc) |
| Real bulk | COMBAT v5 + cell-type-specific DE tools (B2) | done |
| Association | held-out 50-59, H1/H2 pass (`association_results.md`) | done |
| Fair comparison | competitors at defaults, same NNLS fractions for DE tools; CIBERSORTx out by choice (licence / Docker), BLADE too slow (> 3 h per split) | done; state in Methods |
| Reproducibility | clean install, lock file, 1e-10 (`comparison_reanalysis` C) | done |
| Final code | release repository with v5 only (`program2cell-release`, local) | built; Zenodo DOI at submission |
| Runtime | `runtime_convergence_2026-12-01.md` | done |
| One fraction engine, converged | v5f (PALM-lite everywhere); joint fits unconverged in nuisance parameters, no longer used | done (post-hoc, declared) |
| BayesPrism comparison | dev_bench `bayesprism` on Kang, McF ×2, Zhang, Tahoe tram + COMBAT | done |
| COMBAT finding | `combat_story.py` (interferon spread vs monocyte NF-kB/TNFa) | done (all arms, splits 30-39) |
| Non-calls informative | `noncall_informative.py` | done (post-hoc) |
| Novelty vs prior work | literature check 2023-2026 | to do (step 2) |
| Worked example | idasanutlin / TP53 per cell line | optional panel (Fig. 1 or ED) |

## 6. Decisions (recorded)

1. COMBAT is the real-bulk validation (2026-11-23). PTB appears only as the design-limit example (ED 2), not as a
   biological finding (2026-11-26).
2. Association section: run and passed; ED 4 + one sentence (2026-11-30).
3. Main vs supplementary split as in section 4 (2026-11-30).
4. Spatial data (Visium) not used; scRNA-seq references only (2026-11-30).
5. CIBERSORTx high-resolution mode not run (user decision).
6. Presubmission enquiry recommended before full submission.
7. Report only PALM v5, in its best-performing form: v5f, PALM-lite fractions everywhere (2026-12-01).
8. Power stays in the paper as matched-rate power (main) and own-threshold power (ED 3); not removed
   (2026-12-01). No method change to gain power before submission (would need a new freeze).
9. COMBAT told as a finding (interferon spread refuted, monocyte reprogramming recovered); BayesPrism run on a
   subset (2026-12-01; overrides the earlier "InstaPrism only" choice for this purpose).

## 7. Work plan (remaining)

| Step | Work | Status |
|---|---|---|
| 0 | Verify format limits on the current author guide | to do |
| 1 | Final numbers | v5f, COMBAT, BayesPrism done; then regenerate Fig. 2, ED, ST with v5f |
| 2 | Literature check and claim-to-source map (nature-citation) | to do |
| 3 | Fig. 1 schematic; Fig. 2 and ED 1-4 | Fig. 2, ED 1-4 done |
| 4 | Main text + abstract, Online Methods | to do |
| 5 | Supplementary tables ST 1-5 (+ ST 1b) | done (`docs/tables/paper1/`) |
| 6 | Code release: push release repo, tag, Zenodo DOI, licence | repo built locally; push on user request |
| 7 | Mock review, statistics check, data availability | to do |
| 8 | Presubmission enquiry, then submission | to do |

## 8. Risks

| Risk | Mitigation |
|---|---|
| Editors see a full method, not a brief one | presubmission enquiry; lead with the critique |
| "Benchmarks only, no biology" | COMBAT told as a finding (interferon spread refuted by same-patient single-cell data; monocyte NF-kB/TNFa recovered); worked example; association section in ED |
| Convergence of the Bayesian fit | resolved: reported results use PALM-lite fractions (no MCMC); joint fit documented as an option with its caveat |
| "Why not BayesPrism / CIBERSORTx?" | BayesPrism run (ED 5): same as InstaPrism on every measure; CIBERSORTx not run (licence / Docker), stated |
| Post-hoc engine switch looks like tuning on held-out data | declared; frozen joint-fraction rows in ST 5; differences small and mixed (coverage −0.02, power +0.04) |
| Fairness (tuned method vs default competitors) | method frozen before held-out; competitors at documented defaults; same fractions where possible |
| "PALM is safe because it rarely calls" | matched-rate power (Fig. 2b); informative non-calls; power limits explained (small types, small effects) |
| Novelty challenged (BLADE, Statescope) | claim calibration and the known-answer critique, not "first per-type pathway activity" (`research_plan.md` §3.6 claims to avoid) |
| PBMC intervals conservative | state it; it errs on the safe side; Paper 2 targets it |
