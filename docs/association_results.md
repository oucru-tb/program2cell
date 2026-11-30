# Association section: held-out results (splits 50-59)

Run 2026-11-30 at commit 478ad9d. Plan and decision rule: [association_section_plan.md](association_section_plan.md), section 4.
Scorer: `scripts/experiments/association_compare.py` (N_BOOT 4000). Raw output:
`benchmarks/dev/association_heldout_score.txt`.

## Verdict

**H1 and H2 pass on all three primary rows and pooled.** Under the pre-registered wording:
"PALM reduces false cell-type associations without losing ranking."

PALM also misses more true associations than the standard workflow (pooled power −0.27). The plan asks for the
trade-off to be shown (panel b), so it is reported here with the main result.

## Decision table

PALM unmixing minus the standard workflow (InstaPrism + correlation); 90% two-stage bootstrap.

| Dataset | Bulk | False-call rate diff | H1 | AUROC diff | H2 | Power diff |
|---|---|---|---|---|---|---|
| McFarland idasanutlin gradient | assembled | −0.532 [−0.605, −0.457] | pass | +0.023 [−0.044, +0.091] | pass | −0.244 [−0.367, −0.128] |
| McFarland trametinib gradient | assembled | −0.525 [−0.611, −0.438] | pass | +0.001 [−0.013, +0.014] | pass | −0.024 [−0.079, +0.000] |
| COMBAT COVID severity | real bulk | −0.561 [−0.662, −0.457] | pass | +0.091 [+0.002, +0.183] | pass | −0.530 [−0.634, −0.426] |
| **Pooled (3 primary rows)** | | **−0.540 [−0.591, −0.489]** | **pass** | **+0.039 [+0.001, +0.077]** | **pass** | −0.266 [−0.322, −0.212] |
| COMBAT (further row) | real bulk, own-cohort reference | −0.414 [−0.512, −0.308] | pass | +0.198 [+0.103, +0.287] | pass | −0.229 [−0.339, −0.118] |
| COMBAT (further row) | sc pseudo-bulk | −0.197 [−0.294, −0.095] | pass | −0.166 [−0.252, −0.078] | **fail** | −0.458 [−0.590, −0.330] |

Secondary comparison, PALM minus the lab workflow (InstaPrism → GSVA → Spearman → BH), pooled:
false-call rate −0.582 [−0.635, −0.531], AUROC +0.077 [+0.035, +0.125], power −0.225 [−0.289, −0.156].

## Absolute numbers per arm

| Dataset | Bulk | Arm | False-call rate | Permutation false-call rate | Power | AUROC | Interval coverage |
|---|---|---|---|---|---|---|---|
| McF idasanutlin | assembled | PALM | 0.123 | 0.017 | 0.640 | 0.848 | 0.795 |
| | | standard | 0.655 | 0.102 | 0.884 | 0.825 | – |
| | | lab | 0.719 | 0.029 | 0.814 | 0.710 | – |
| McF trametinib | assembled | PALM | 0.144 | 0.076 | 0.976 | 0.987 | 0.860 |
| | | standard | 0.669 | 0.140 | 1.000 | 0.986 | – |
| | | lab | 0.964 | 0.086 | 0.988 | 0.879 | – |
| COMBAT | real | PALM | 0.187 | 0.047 | 0.094 | 0.538 | 0.871 |
| | | standard | 0.748 | 0.073 | 0.624 | 0.447 | – |
| | | lab | 0.516 | 0.055 | 0.581 | 0.552 | – |
| COMBAT | real, own ref | PALM | 0.198 | 0.088 | 0.271 | 0.567 | 0.759 |
| | | standard | 0.612 | 0.100 | 0.500 | 0.369 | – |
| | | lab | 0.578 | 0.000 | 0.720 | 0.607 | – |
| COMBAT | sc pseudo-bulk | PALM | 0.136 | 0.098 | 0.125 | 0.523 | 0.829 |
| | | standard | 0.333 | 0.076 | 0.583 | 0.689 | – |
| | | lab | 0.388 | 0.000 | 0.500 | 0.595 | – |

Checked against the honesty rows of the rule:

- **PALM's false-call rate is above 0.1 on every row (0.12–0.20).** That is 2–5× lower than the standard
  workflow, but it is not nominal. The text should say "reduces", never "controls", false associations.
- PALM's permutation false-call rate is ≤ 0.1 on every row (0.02–0.10). The standard workflow exceeds 0.1 on
  trametinib (0.140). The lab workflow stays ≤ 0.1 everywhere.
- Coverage of PALM's change interval is 0.86–0.87 on trametinib and COMBAT real. It is 0.80 on idasanutlin,
  0.83 on sc pseudo-bulk and 0.76 on COMBAT with its own-cohort reference. Those three are below the 0.85
  target.

## What it means

- Correlating deconvolved cell-type scores with a clinical variable gives false associations at 0.52–0.96
  on the primary rows (standard and lab workflows). PALM unmixing cuts this to 0.12–0.20 and ranks pairs at least as well. On COMBAT real
  bulk it ranks them better: the standard workflow's AUROC there is below 0.5.
- Power is the cost:
  - On trametinib it is nearly free (−0.02).
  - On idasanutlin it is −0.24.
  - On COMBAT real bulk PALM finds 9% of true associations against 62% for the standard workflow. Most of
    the standard workflow's calls on that row are false.
- The single failure is on the further row, sc pseudo-bulk: H2 fails, so ranking is lost (AUROC 0.52 vs
  0.69). Under the rule's wording this row reads "reduces false associations but is more conservative".
  This row was a secondary check and does not change the primary verdict. It must still appear in the
  supplementary table.
- N2 (descriptive, McFarland only): for null pairs, activity correlates with other types' true fractions
  about equally for PALM and InstaPrism (share with p < 0.1: 0.27 vs 0.30 on idasanutlin, 0.17 vs 0.21 on
  trametinib). PALM's lower false-call rate therefore comes from its interval, which accounts for the
  leakage, not from activity estimates that are free of it.

## Declared deviations from the plan

1. The bootstrap resamples splits, then pairs, not splits then patients, because resampling patients would
   need a refit (committed in 5f97d12 before any 50-59 result).
2. The lab workflow arm (GSVA + Spearman + BH) and N2 were added on 2026-11-30. They were checked on
   development splits 0-9 only (b597a0f), before the held-out run.
3. No output from splits 50-59 was inspected while the code was written. The scorer was frozen at 5f97d12.

## For the Brief Communication

Per plan section 6, this goes in the supplement as panel a (false-call rate per arm and dataset with 90%
CI, line at 0.1), with this table. The power trade-off and the sc pseudo-bulk H2 failure are stated in the
legend.
