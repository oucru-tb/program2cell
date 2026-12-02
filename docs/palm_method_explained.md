# program2cell and its PALM model, explained simply

*What the method does, how it works, and what the evidence says (final version for Paper 1, updated
2026-12-02; method freeze v5, reported with PALM-lite fractions on every dataset, "v5f").
Plain words first, then the precise version, then where the simple story breaks down. The formal
definitions are in `method_spec.md` and `model_dag.md`; this file is the explanation. The held-out numbers
are in `heldout_v5_results.md`, the comparison with other tools in `comparison_reanalysis_2026-11-26.md`, the
association test in `association_results.md`.*

**Final method.** The released package contains only the v5 method (`estimator="v5"`, the default; `"diff"` /
`"ols"` as the fast and covariate settings). The experimental estimators kept in the development repository for
comparison (v4, direct, unmix-only, per-pair) are not part of it.

**Names.** **program2cell** is the tool (the package, formerly palm-bulk). **PALM** is the Bayesian model at
its core, which estimates each sample's cell mix. The per-cell-type changes come from calibrated steps built
around that model (section 4).

**What changed in v5.** v5 gives the same estimates as v2; only one kind of 90% range is narrower, and it is
still checked against a known answer (stage D, section 4). It passed its pre-registered held-out test on
2026-11-17 and is the package default (`estimator="v5"`).

**Reported form (2026-12-01).** All paper numbers use v5 with PALM-lite fractions (`engine="lite"`, the
fast multinomial EM; no MCMC). The full Bayesian joint fit is kept as an option, but three of its four stored fits
had not converged, and the lite form was as safe and slightly more powerful on held-out data (stage A). This changed the fraction engine on four datasets, not the estimator, and is declared as a
post-hoc change.

---

## 1. The problem in one picture

A bulk RNA-seq sample is a smoothie. You blend many fruits (cell types) and taste only the whole glass (the
total reads of each gene). Two things can change the taste:

- **The recipe changed.** There is more mango than before (more monocytes, fewer T cells).
- **The fruit changed.** The mangoes themselves got sweeter (monocytes switched on an interferon program).

A plain bulk analysis tastes "sweeter" and stops there. program2cell answers four questions, from bulk
counts plus a single-cell atlas:

1. **How much of each fruit:** cell-type fractions per sample.
2. **How each fruit changed:** for each cell type and known gene program (PROGENy pathways such as
   interferon, TNF-α/NF-κB, hypoxia, or curated Reactome sets), the change between groups (TB vs healthy,
   treated vs control), with a 90% range.
3. **Who is responsible:** each cell type's share of the bulk change, split into "more cells" and "cells
   changed".
4. **How sure, and what this design can resolve:** every answer has an interval that was checked against
   a known answer, plus the smallest change this study could detect.

---

## 2. The building blocks

### 2.1 What a cell type looks like: the reference `B`

From the single-cell atlas we know, for each cell type, what share of its reads goes to each gene: `B[c, g]`.
It is built from pseudo-bulks per donor (summing one type's cells in one donor), averaged across donors.

**Where the simple story breaks:** `B` is the *average* cell of that type in the atlas, not a "resting" cell.
An atlas contains activated cells too. That is fine for group comparisons (the baseline cancels), but it has
two consequences:
- use healthy donors of the atlas for a disease cohort, so the baseline is a known state;
- merge activation-state clusters ("IFN-stimulated monocytes") into their parent type. Otherwise a cell that
  switches a program on is counted as *more cells of another type* instead of *cells changed*.

The reference must come from a comparable platform. A single-cell RNA-seq reference works for RNA-seq bulk;
on microarray whole blood it does not (section 8, Berry re-analysis).

### 2.2 What a program does: `G`

A program is a list of genes with weights (`G[p, g]`). With PROGENy, a positive weight means "goes up when
the program is on", a negative one "goes down", and the size says how strongly; each program is rescaled so
its median |weight| is 1, which keeps `delta` on a comparable scale. Curated sets (Reactome) have weight 1
for every member gene. The same weights are used in every cell type.

### 2.3 How active a program is: `delta`

`delta[i, c, p]` says how strongly program `p` is switched on in cell type `c` of patient `i`, relative to
`B`. Every patient has their own value:

> profile of cell type c in patient i = B × exp(sum over programs of delta × program weights), rescaled to
> add up to 1.

With `delta = 1` for interferon in monocytes, an interferon gene with weight 1 is multiplied by e ≈ 2.7 in
monocytes. Multiplying (on the log scale) matches how regulation works: programs double or halve genes.

### 2.4 Mixing and noise

> expected share of gene g in sample i = Σ over cell types of (fraction of reads from c) × (profile of c)

The fractions are **read fractions**: a monocyte makes more RNA than a T cell, so read fractions are
converted to cell fractions with each type's RNA content. Counts scatter around the expected value as
negative binomial noise, with one dispersion per gene.

**Where it breaks:** RNA content is the mean UMIs per cell in the atlas. That mixes true RNA content with
capture efficiency (worst for neutrophils), carries no uncertainty, and is the same in TB and healthy. If
activated cells make more RNA, that can only show up as "more cells". Blood counts would fix this.

---

## 3. Groups: how a disease enters

For each patient with disease status `D` (0 healthy, 1 TB):
- **Composition:** the cell mix shifts with disease (`gamma`).
- **Activity:** each program in each cell type shifts with disease (`beta`).

`beta` per cell type and program is the main answer. The contributions (section 4, stage E) combine it with
the fractions.

**One quantity, two estimates.** PALM has its own parameter for `beta`, but it is used only inside the model.
The reported value, written `β̂` where the difference matters, comes from stage D (section 4), which is
checked against a known answer.

**Known covariates** (age, sex, site, batch, HIV status) enter the unmixing, so a difference in them is not
read as disease. With covariates, the effect step uses regression weights (OLS) instead of a plain difference
of means. Paired designs (the same patient twice) and weighting for non-randomised groups (IPW / AIPW) are
supported. A continuous measure instead of two groups goes through section 6.

---

## 4. How the answer is computed: five stages

The first version of this method (October 2026) read everything off one Bayesian model. Benchmarks with a
known answer showed that its per-cell effects were biased and its intervals too narrow when cell types
spill into each other. Making that one model more cautious does not fix it: tempering its likelihood (the
head-to-head test on development splits, `methods_cut_model.md` section 3) left its own 90% ranges covering the
truth only 50% of the time, against 97% for the calibrated steps. So the frozen method keeps the model for what it does well, the cell mix, and computes the per-cell
changes with separate steps that are checked against a known answer. In statistics this is a **cut model**:
the cell mix flows forward into the effect step, but the effect step does not feed back into the cell mix
(`methods_cut_model.md`).

### Stage 0 (optional, real bulk): platform correction

Bulk and single-cell protocols capture genes differently: a gene can look twice as high in bulk for purely
technical reasons. `correct_platform` estimates one offset per gene and removes it. One offset for all
patients, so a disease difference is not absorbed. Offsets can come from the study itself (self offsets),
from paired bulk and single-cell samples, or be anchored on a healthy group of known composition.

**Where it breaks:** the study's *average* composition cannot be identified from the bulk alone, so fraction
accuracy stays limited on real bulk. On COMBAT, raw real bulk loses the cell-type attribution (r 0.05 with the
truth); a platform offset restores much of it (r 0.25–0.43).

### Stage A: the cell mix (the PALM model)

PALM is a Bayesian model of the whole smoothie (sections 2–3). It is fitted in two steps: each sample is
summarised around its best fit, then NUTS samples the population-level parameters. Its posterior draws
of the cell mix (50 per patient by default in `program_deconvolution`), so the uncertainty about the mix is carried forward. PALM-lite is a
fast approximation (multinomial EM on the same mixture of reference profiles) that returns one mix per patient.

**The reported results use PALM-lite.** Three of the four joint fits stored for Kang, Zhang and McFarland (run
without convergence checks) had not converged (maximum R-hat 6e10 and 1e8 on McFarland, 2.08 on Zhang; Kang 1.01;
the fractions themselves were stable, median R-hat 1.00), and a converged fit with the paper's settings takes hours. On the
held-out splits, v5 with PALM-lite instead of the joint fit gave the same false calls (−0.002), more power
(+0.04 [−0.01, +0.09]), better ranking (AUROC +0.04) and slightly lower coverage (−0.02; lowest dataset 0.871,
still above the 0.85 target). PALM-lite needs about 2.5 s per sample for the whole pipeline (43 min for 1,000 samples;
`runtime_convergence_2026-12-01.md`). Fraction errors from PALM-lite do not make the effect ranges dishonest:
stages C and D measure the error that wrong fractions cause, with PALM-lite's own fractions.

The joint fit's own fraction ranges are too narrow (90% ranges cover 44–75%), so fraction uncertainty is not a
claim of the method.

### Stage B: split each patient's reads between cell types (reallocation)

Each gene's reads are shared out between cell types in proportion to fraction × reference profile, and each
type's share is scored on the `delta` scale. This is the first step of BayesPrism/InstaPrism with a fixed
reference.

**Where it breaks, and why the next two stages exist:** the split uses the *unchanged* profiles. So a cell
type that switched a program on keeps only part of its change (attenuation), and the rest leaks into the
other cell types (spillover). Every deconvolve-then-test workflow has this problem; it is what makes
InstaPrism + t-test call changes in cell types that did not change.

### Stage C: calibrate on atlas donors with a known answer

We build synthetic bulk samples from atlas donors that were not used for the reference: half of each donor's
cells make a bulk with known fractions, the other half give the true activity. Running stage B on these shows
how much each type's activity is attenuated, and the leftover errors set the width of the 90% ranges. Because
the ranges come from errors measured against a truth, they are honest by construction, not by assumption.

### Stage D: undo the spillover across patients (the effects router)

The spillover follows a known pattern: how much of type k's change appears in type c depends on each
patient's fractions and the reference. Across many patients with different mixes, that pattern can be
inverted: **unmixing** solves for the per-cell changes that, after spilling, explain what reallocation saw.

Two estimates are available for each program:
- **unmixed:** less biased, but its range is wide when the cell mix barely varies between patients;
- **calibrated reallocation:** stable, with a range widened to the spillover error simulated for this study.

The rule (unchanged since v2): use the unmixed estimate where its range is narrower; but if a cell type's
unmixed value falls outside its calibrated range, keep the calibrated one (the guard). A design check with
about 10 simulated cohorts, built from real reference counts with this study's fractions and design, supplies
the spillover error.

**The v5 change: size-matched widening.** The spillover error grows with the size of the changes: a big
change in one cell type leaks more into its neighbours than a small one. v2 widened the calibrated ranges by
the spillover error of all simulated cohorts, including ones with much larger changes than the study shows.
v5 uses only the simulated cohorts whose planted changes are no larger than this study's own estimates. Same
estimates, narrower ranges where the study's changes are small, and the ranges still cover the truth at the
nominal rate (section 8). A study with large changes gets wide ranges, as it should.

### Stage E: the readouts

| Answer | What it means |
|---|---|
| Per-cell change `beta` ± 90% range, call | Did this cell type change this program between groups? Called when the range excludes 0 |
| Contributions | Each cell type's share of the bulk change, split exactly into "more cells" and "cells changed" (Shapley rule: average over both orders, like splitting a bill fairly) |
| Shared response | When every type responds (interferon), the program-level change instead of a per-type split |
| Robustness | How strong an unmeasured confounder would have to be to explain the change away |
| Design limit | The smallest per-type change this design can resolve |

Calls use 90% ranges, pair by pair, with no correction for testing many pairs; that is already the lenient end.
A stricter option (`calls="bh"`, Benjamini–Hochberg over the study's pairs) exists for screens with many
programs.

---

## 5. Why some intervals are long, and why that is right

A long range is the method telling you that this design cannot separate this cell type's change from its
neighbours'. It happens when the type is rare, when its fraction barely varies between patients, or when its
program genes look the same as another type's. A short range in that situation would be a guess presented as
a measurement: InstaPrism + t-test gives short ranges there and calls changes that did not happen. The
design-limit readout says in advance how large a change must be to show up.

**A worked example (PTB, MDR vs drug-sensitive TB, 148 vs 148 whole-blood samples).** Sample noise alone would
give 90% half-widths of about 0.035; the reported half-widths have a median of 0.11, and about 70% of that is
spillover between cell types, not noise. A spike-in test on the real counts showed what the design can see: a
+0.3 interferon-γ change planted in neutrophils or CD14 monocytes was recovered (+0.32, +0.36) and called; the
same change planted in B, T, NK cells, DC or CD16 monocytes barely moved their estimates. More samples or a lower
threshold do not fix that; only a reference that separates those types better would. Lowering the level to 80%
added no calls and raised false calls on held-out data (`ptb_sensitivity_2026-11-25.md`).

**Why PALM misses some real changes (power).** Power is the share of real changes (true change ≥ 0.1 on the
known program) that are called with the right sign. On held-out data it is 0.63–0.66 for PALM, against 0.96 for
current practice, which calls almost everything, including half of the unchanged pairs. The misses have clear
causes:
- **Small cell types.** In Kang, PALM finds the interferon change in monocytes (0.9) and T cells (0.8) but not in
  B or NK cells (0). Those types are 4% of the reads and their fractions barely vary, so their range is about
  1.0 wide against 0.3 for monocytes.
- **Small changes.** Power is 0.70 for true changes of 0.1–0.2, 0.79 for 0.2–0.4 and 0.95 above 0.4.
- **Shared responses.** When every type responds, splitting the bulk change between them is uncertain, and
  the range says so.
- **Honest ranges.** The missed pairs sit just inside the range: the median missed pair has a true change 1.2×
  the half-width, against 2.1× for called pairs.

So low power is the limit of what bulk data can show, not wasted signal. Held at the same false-call rate as
PALM (0.022), every other pipeline has equal or lower power (section 8).

**Is it a Bayesian method?** For the cell mix, yes. The per-cell change is a calibrated, spillover-aware
estimate, because that was both more accurate and more honest on benchmarks with a known answer than the
model's own posterior (stage 4 intro).

---

## 6. Cohorts with one group only (e.g. TB patients only)

Without a comparison group there is no disease effect. The question becomes: does a cell type's program
follow a clinical measure `z` (bacterial load, severity, cavitation) across patients?
- Correlating each patient's per-type activity with `z` inherits spillover: in the first McFarland gradient
  test, 63% of unchanged pairs were called.
- `associate_unmix` puts `z` into the unmixing instead of the 0/1 group. On its pre-registered held-out test
  (splits 50–59, 2026-11-30; `association_results.md`) it cut false calls from 0.66–0.75 (InstaPrism +
  correlation) to 0.12–0.19 on all three primary datasets (McFarland idasanutlin and trametinib gradients,
  COMBAT COVID severity), ranking pairs as well or better (pooled AUROC +0.04). Both decision rules passed.
- The cost is power (pooled −0.27), and PALM's own false-call rate stays above 0.10. Say "reduces", not
  "controls", false associations. On COMBAT single-cell pseudo-bulk (a further check) its ranking was worse
  than correlation's.

---

## 7. How it is tested

**Datasets with a known answer** (benchmarking.md): pooled cancer cell lines with real drug responses
(McFarland; Tahoe-100M, 4 drugs), stimulated blood cells (Kang IFN-β; Parse, 5 cytokines; Zhang), and
COVID-19/sepsis blood with paired bulk and single-cell data from the same people (COMBAT). The truth per cell
type comes from held-back cells.

**Competitors,** each followed by the usual test: InstaPrism, CIBERSORT, NNLS reallocation, a naive bulk
score; the cell-type-specific DE tools TOAST and TCA; since 2026-11-26 also bMIND and ENIGMA
(`comparison_reanalysis_2026-11-26.md`). CIBERSORTx high-resolution mode (Docker and a licence token) was left
out by choice; BLADE did not finish one split in 3 hours and is not reported.

**Scores:** coverage of the 90% ranges (target ≥ 0.90), false calls on unchanged pairs (true change < 0.05),
share of true effects ≥ 0.1 called with the right sign (power), correlation with the true effects.

**Pre-registration.** Each version was frozen (git tag) and its decision rule written before its held-out
splits were run, once, with no retuning:

| Version | Held-out splits | Result |
|---|---|---|
| v2 (`method-freeze-v2`) | 20–29 | passed; became the Paper 1 method |
| v4, gated stacking (`method-freeze-v4`) | 40–49 | **failed** its safety rules (McFarland false calls 0.12); not adopted |
| v5 (`method-freeze-v5`) | 30–39 | **passed**: power higher than v2 at equal safety; current default |

Any later change needs a new tag and new, unused splits.

---

## 8. What the evidence says

Cell-line results (McFarland, Tahoe) and blood-cell results (Kang, Parse, Zhang, COMBAT) should be read
separately: PROGENy's programs were learned largely from cell lines, so the cell-line benchmarks test the
spillover machinery more than the programs. For blood, Kang's recall is the realistic expectation.

**Held-out v5 (splits 30–39, 13 datasets, run once; heldout_v5_results.md):**
- Reported form (v5f, PALM-lite fractions): the ranges covered the truth on every dataset (0.871–1.000; mean
  0.960), false calls on unchanged pairs averaged 2.1%, and responder AUROC was 0.815. (Frozen joint-fit rows:
  0.897–1.000, mean 0.967, false calls 2.2% as a mean of dataset means (`heldout_v5_results.md` reports 0.023
  with its own averaging); the four datasets whose engine changed are compared in supplementary table 5.)
- v5 vs v2 (the pre-registered held-out comparison, on the frozen joint-fraction rows): power +0.047
  [+0.010, +0.097] at equal safety (coverage −0.009, false calls +0.003). The gain is in
  blood (PBMC power +0.084); cell lines are unchanged.
- Power on the known program is uneven (v5f, own threshold): McFarland trametinib 1.00, Tahoe trametinib 0.94,
  McFarland idasanutlin 0.90, Tahoe RMC-6236 0.73, Tahoe encorafenib 0.50, Kang 0.48, Tahoe gemcitabine 0 (Parse
  and Zhang have no known program).

**PALM vs current practice (same splits):**

| Pipeline | Coverage | False calls on unchanged pairs | Power |
|---|---|---|---|
| **PALM (v5f)** | **0.960** | **0.021** | 0.65 |
| InstaPrism + score + t-test | 0.407 | 0.538 | 0.955 |
| CIBERSORT + score + t-test | 0.422 | 0.526 | 0.955 |
| Bulk score, no deconvolution | 0.372 | 0.582 | 0.955 |
| TOAST + ULM | – | 0.095 | 0.67 |
| TCA + ULM | – | 0.142 | 0.58 |
| bMIND + ULM | – | 0.260 | 0.83 |
| ENIGMA + ULM | – | 0.508 | 0.91 |

**At a matched false-call rate** (each pipeline given an oracle threshold set from the truth, so its false-call
rate is 0.022, about PALM's own; `matched_fpr.py`), PALM has the highest power: 0.68, against 0.64 for CIBERSORT +
score (a tie: +0.04 [−0.03, +0.13]), 0.51–0.54 for InstaPrism, NNLS, TOAST and bMIND, 0.44–0.46 for ENIGMA and the
bulk score, and 0.35 for TCA (PALM ahead by +0.14 to +0.34, all CIs above 0). The lead narrows as the allowed rate
rises; at 0.10 most pipelines tie with PALM and CIBERSORT + score is ahead (0.79 vs 0.72). Only PALM reaches a low
false-call rate without an oracle.

**BayesPrism** (run on 5 datasets with the same inputs as InstaPrism, 50 held-out splits;
`benchmarks/dev/bayesprism_ed5.txt`) is interchangeable with InstaPrism for program effects: effect r 0.853 vs
0.852, matched-rate power 0.65 vs 0.66, at about 20 times the run time (median 21 min vs 1 min per run). PALM leads it by +0.21 [+0.11, +0.31] at
the matched rate.

**Non-calls carry information** (post-hoc, `noncall_informative.py`). A pair without a call is either "no change
of 0.2 or more" (its whole range lies inside ±0.2) or "undetermined". Three quarters of PALM's non-calls rule
out a change of 0.2 or more, and these are wrong 0.2% of the time; most true changes PALM misses come back as
"undetermined", not as "no change".

Current practice calls a change in about half of the cell types that did not change (InstaPrism, CIBERSORT and bulk score: 31–36% in
blood, 78–84% in cell lines); its power is high because it calls nearly everything. The PALM module turns any pipeline's fractions
into calibrated effects (InstaPrism or CIBERSORT fractions + PALM: false calls 0.015–0.026; supplementary table 1b). The cell-type-specific
DE tools (rows TOAST to ENIGMA, all 13 datasets, power on the known program; added 2026-11-27) make 4–24 times more
false calls than PALM. PALM's power equals TOAST's (−0.02 [−0.10, +0.07]) and is above TCA's (+0.08 [+0.00,
+0.16]); bMIND and ENIGMA have more power (+0.18, +0.28) only by calling many pairs (responder AUROC 0.48 and 0.40
vs PALM 0.82; supplementary table 1b).

**Real bulk, COMBAT sepsis vs healthy (125 whole-blood samples, truth from the same people's single-cell data):**
coverage 0.93–0.98 in every setting; PALM makes 1–2 calls of 49 per split, with 0.1–0.7 of them on unchanged
pairs, and its estimates track the truth best (within-program r 0.50–0.62). The other workflows on the same real
bulk (BH q < 0.1, platform-corrected bulk): TOAST 3, TCA 8, ENIGMA 16, bMIND 24, BayesPrism + t-test 35 and
InstaPrism + t-test 38 calls per split, most of them on unchanged pairs (InstaPrism 29 of 38) and up to 15 with
the wrong sign. The standard workflow also finds more true changes than PALM (3–4 vs 1 per split), at about 7–8
false calls per true one. TOAST and TCA could not run on raw bulk at all (`comparison_reanalysis_2026-11-26.md`).

*The finding.* The other workflows report an interferon (JAK-STAT) increase in nearly every circulating immune
cell type (B, both monocyte types, CD4 and CD8 T, NK, DC; in 70–100% of patient subsets for the standard
workflow). The same patients' single-cell data show no JAK-STAT change in any of them (−0.03 to +0.03). The bulk
interferon signal is real, but it cannot be placed in these cell types. PALM's estimate picks it up too (+0.11 to
+0.15) and its ranges do not call it, except CD4 T in half the subsets. What the single-cell data do show is
monocyte reprogramming: CD14 monocyte NF-κB down (−0.27) and TNFα up (+0.28); PALM calls both in half the
subsets on platform-corrected bulk. The standard workflow finds the TNFα increase too (every subset), but not the
NF-κB decrease (10%). Dendritic cells also change (0.13–0.27); PALM calls none of these, while InstaPrism + t-test
finds most of them (80–100% of subsets), alongside its 29 calls per subset on unchanged pairs. Subsets share patients, so this is robustness, not independent
replication (`combat_story.py`).

**Real whole blood with a sorted-cell answer (Berry 2010 TB, microarray):** the single-cell reference does not
transfer to Illumina arrays; every method's fractions were far off (DC 11–32%, CD4 T ≤ 1%). PALM made no calls,
and every range covered the sorted-cell truth; the other tools made calls, 1–4 of them on unchanged pairs. This
dataset shows the method fails safe, not that it attributes correctly on arrays.

**Reproducibility.** A fresh install with the pinned versions (`requirements-lock.txt`, Python 3.12) reproduced a
held-out run (Kang split 30, frozen v5) to 1.2e-10 with identical calls, and the release repository reproduces the
reported v5f run on the same split to 5e-11 (`benchmarks/dev/release_repro_check.txt`). Other library versions give
the same conclusions but not identical ranges.

**In short:** honest on unseen data and on real bulk; far fewer false calls than current practice and, at a matched low
false-call rate (0.022), the most power (at higher rates CIBERSORT + score catches up and passes it); its non-calls usually rule out a large change; power is good in cell
lines and major blood types, limited for minor blood types and on real bulk.

---

## 9. Limits to keep in mind

- **A cell type missing from the reference gives confidently wrong answers.** Its signal is absorbed by the
  types that are present, and there is no detector for it yet. For whole-blood TB samples, the reference must
  include neutrophils (the COMBAT PBMC + GSE188288 neutrophil reference does).
- **Minor blood types are hard to resolve in whole blood.** With neutrophils at about half of the reads, B, T,
  NK, DC and CD16 monocyte changes are attenuated toward zero (section 5). Report them as "not resolvable",
  not as "no change".
- **A large neutrophil change can leak into minor types.** In one spike-in, a +0.3 neutrophil interferon-γ
  change produced 3 calls in other types, two of them with the opposite sign. Check minor-type calls that sit
  next to a strong neutrophil call.
- **Whole blood has contaminants** that vary per sample: globin and platelet reads. Mask them before fitting.
- **Broad responses are the hard case.** When every cell type responds (interferon in TB), the per-type
  split is least accurate, and the method may report the program-level change instead.
- **Power depends on the design.** With little variation in the cell mix between patients, rare types get
  wide ranges (section 5).
- **Real bulk loses accuracy** through the platform gap (stage 0); microarray bulk needs a reference from the
  same platform.
- **Fraction ranges are too narrow** (stage A); the effect ranges are not.
- **The full Bayesian joint fit is slow and must be checked for convergence** (hours for a converged fit on a
  large study); the reported results use PALM-lite fractions.
- **Programs are known and the same in every cell type.** The method measures known programs; it does not
  discover new ones.
- **Association, not causation.** "Cells changed" means "the cells responded" only in a randomised or
  well-adjusted design; the robustness readout says how fragile a call is.

---

## 10. The whole method in five sentences

1. Each cell type has a reference profile from a healthy atlas, and each gene program is a known set of up
   and down genes.
2. PALM, a model of the bulk as a mixture of those profiles, estimates each patient's cell mix (in its fast
   form, PALM-lite, used for all reported results; the full Bayesian fit is optional).
3. Each patient's reads are split between cell types, and the split's bias is measured on atlas donors with
   a known answer, which also sets honest 90% ranges.
4. Across patients, the spillover between cell types is undone where the design allows it, and the remaining
   ranges are widened by the spillover error of simulated studies like this one, with changes of this size.
5. The changes and the cell mix together say who drives a program's change in bulk: more cells, or cells
   changed.
