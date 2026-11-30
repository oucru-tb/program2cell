# Runtime, scaling and convergence of the joint fit (2026-12-01)

Scripts: `scripts/experiments/runtime_scaling.py` (output in benchmarks/dev/runtime/). Cohorts are resampled
from Kang split 30, with N = 50, 150, 300 and 1000 bulk samples. Wall clock, 4 threads, one Windows laptop CPU.

## 1. Run time

| Step | N = 50 | 150 | 300 | 1000 |
|---|---|---|---|---|
| **PALM v5, PALM-lite fractions** (whole pipeline: fractions, calibration, design check, effects) | 148 s | 405 s | 881 s | 2562 s (43 min) |
| PALM `diff` (fast setting) | 1 s | 1 s | 1 s | 4 s |
| PALM joint NB fit, package defaults (fractions only) | 931 s | 3781 s | 8638 s | 40373 s (11 h) |
| PALM joint NB fit, paper settings | see section 3 | | | |
| TOAST | 8 s | 7 s | 9 s | 12 s |
| TCA | 6 s | 6 s | 8 s | 10 s |
| bMIND | 37 s | 78 s | 166 s | 521 s |
| ENIGMA | 20 s | 80 s | 180 s | 220 s |
| InstaPrism (held-out runs, median) | 59 s per run | | | |

- PALM v5 scales linearly, at about 2.5 s per sample, so 1000 samples take under an hour on a laptop. Most of
  that time is the design check (10 simulated cohorts).
- The joint Bayesian fit is the slow step. It grows faster than linearly and takes hours above about 150 samples.
  PALM-lite fractions are the practical choice for large cohorts, and v5's calibration accounts for their error.
- The cell-type-specific DE tools are faster, but they give no calibrated interval (section A of
  `comparison_reanalysis_2026-11-26.md`).

## 2. Convergence of the joint fits behind the paper (found 2026-12-01)

The held-out v5 effects use joint NB fraction draws where they exist: Kang, Zhang and both McFarland datasets.
Tahoe and Parse use PALM-lite (EM, no MCMC). The stored fits were run with `check=False`. Their diagnostics,
splits 30-39:

| Dataset | max R-hat (all parameters) | min ESS | max divergences | split R-hat of the fractions: max / median / share > 1.05 |
|---|---|---|---|---|
| Kang | 1.01 | 257 | 0 | 1.07 / 1.00 / 0.01 |
| McFarland idasanutlin | 6e10 | 1 | 15 | 1.13 / 1.00 / 0.03 |
| McFarland trametinib | 1e8 | 1 | 16 | 1.09 / 1.00 / 0.02 |
| Zhang | 2.08 | 1.2 | 486 | 1.11 / 1.00 / 0.02 |

Fraction R-hat is computed from the stored 100 thinned draws, assuming 2 chains stored one after the other.

- **The failure is in population-level nuisance parameters, not in the fractions.** The fractions have a median
  split R-hat of 1.00 everywhere, with 1-3% of values above 1.05. The runtime benchmark with package defaults
  points the same way: at N = 1000 the fractions have R-hat 1.04, while the gene-level and dispersion parameters
  (gamma, kappa, beta) have R-hat 11-55.
- **Effects and intervals are not affected through this route.** v5 takes only the fraction draws. Its
  calibration measures the error that wrong fractions cause, and held-out coverage on these four datasets is
  0.90-0.99.
- **The claims that depend on the joint fit are the fraction-accuracy claim and the label "Bayesian model of
  the cell mix".** Fraction accuracy is measured against the truth, so it stands. A reviewer will still ask
  for R-hat, and R-hat in the 10^8-10^10 range cannot be reported as a converged posterior.

What to do (decision for the user):

1. **Report it.** The posterior over fractions mixes well (R-hat close to 1). Nuisance parameters are weakly
   identified and do not mix, and PALM's fraction intervals are not a claim of the paper (they are already
   stated as too narrow). Cost: none. Risk: a reviewer may not accept it.
2. **Fix it.** Run the joint fits longer and with stronger priors or a reparametrisation of the nuisance
   parameters, then rerun v5 on the affected datasets. This would change held-out results that have already
   been reported, so it needs a new freeze and new held-out splits. Cost: weeks.
3. **Use PALM-lite fractions everywhere in the paper.** v5 with PALM-lite needs no MCMC; it is already the
   engine for 9 of 13 datasets and for large cohorts. The joint fit is then an option, not the default. Held-out
   v5 with lite fractions for Kang, Zhang and McFarland would be a post-hoc check on splits 30-39.

Recommendation: 1 in the paper now, plus 3 as a supplementary check. Section 3 below adds the timing and
convergence of the joint fit run with the paper's settings.

## 3. Joint fit with the paper's settings

(pending: `runtime_scaling.py`, step palm_joint_paper)
