# program2cell user guide

program2cell estimates, from bulk RNA-seq and a single-cell reference:

1. **cell fractions** (PALM, a Bayesian model fitted with NUTS, or its fast approximation PALM-lite),
2. **program activity inside each cell type** per sample, with intervals,
3. for two groups (treated vs control, disease vs healthy), **each program's change per cell type**, with an
   interval and a call, and its split into **cells responding vs the cell mix changing**.

The method is frozen (freeze v5). It was evaluated on held-out known-answer data that were not used to
develop it. [The method in plain words](method.md) explains every step.

## Install

```bash
pip install -r requirements-lock.txt   # exact versions behind the paper (Python 3.12)
pip install -e ".[sc,progeny]"         # + anndata (.h5ad references) and decoupler (PROGENy programs)
pip install -e ".[dev]"                # + pytest and notebook tooling
pytest -q -m "not slow"                # quick checks
```

## Inputs

| Input | Format |
|---|---|
| Reference scRNA-seq | `.h5ad`, raw counts, `obs` columns for cell type and donor |
| Calibration set | pseudo-bulk of reference donors per cell type (`reproduce/build_pseudobulk_from_cells.py`), donors **not** in the bulk |
| Bulk counts | genes x samples, raw integer counts |
| Groups | `treatment` 0/1 per sample; optional `covariates` (N, k) and `groups` (donor ids of paired samples) |
| Programs | CSV `program,gene,weight` (e.g. PROGENy), or `decoupler` PROGENy |

## Workflow

```python
import program2cell as pb
pb.configure_compute("cpu", precision="float64")
ref = pb.from_anndata(adata, "cell_type", "donor_id")
prog = pb.load_programs("progeny.csv")
bulk = pb.correct_platform(bulk, ref)                  # real bulk with a single-cell reference (see Limits)
inp = pb.prepare_inputs(bulk, ref, prog, treatment=T)
table = pb.core.PseudobulkTable.from_h5ad("ref_pseudobulk.h5ad")
cal = pb.calibration_from_table(table, bulk_donors, inp.cell_types, inp.genes, inp.Gmat)
res = pb.program_deconvolution(inp, cal, engine="lite", covariates=X)
res.table()                                            # effects per cell type x program
```

`program_deconvolution` steps:

1. **Fractions** from `engine="lite"` (PALM-lite), `fraction_draws` (a PALM fit: `run_palm_fast(inp,
   likelihood="nb", activity="common", use_m=False).draws["pi"]`), or `fractions` from any other method.
2. **Reallocation**: each sample's reads are split between cell types in proportion to fraction x reference
   profile, and program activity is scored per type.
3. **Calibration** on the reference donors: reallocated activity is mapped to true activity with intervals
   that carry fraction and reference error (conformal).
4. **Effects (freeze v5)**: for each program, each cell type's change comes from unmixing across samples
   (which undoes the spillover of one type's change into the others) or from calibrated reallocation. The
   choice is whichever has the narrower interval after a design check that simulates cohorts with this study's
   design. The intervals carry the treatment's response outside the programs. A pair is called when its
   interval excludes 0.

## Options

| Option | Values |
|---|---|
| `estimator` | `"v5"` (default, the frozen method); `"diff"`, `"ols"`, `"ipw"`, `"aipw"`: calibrated reallocation only (fast; can leak under a shared response) |
| `covariates`, `groups` | adjustment for confounders; within-donor effects for paired samples |
| `decompose=True` | intrinsic (cells changed) vs composition (more cells) part of each bulk program effect, per cell type |
| `calls` | `"interval"` (default) or `"bh"` (Benjamini-Hochberg at `fdr`) |
| `level` | interval level, default 0.9 |
| `n_sim` | cohorts simulated by the design check, default 10 |
| `seed` | random seed (results are deterministic for a seed) |

Outputs (`DeconvolutionResult`): `fractions`, `activity` and `activity_interval` (N, C, P), `effects`,
`effects_interval` and `calls` (C, P), `robustness` (how strong an unmeasured confounder would have to be to
remove a call), `decomposition`, `info` (routes, design check, calibration mode). `table()` and
`table("activity")` give long tables. Cell types and programs are in alphabetical order; align by name.

A sample-level variable instead of two groups (e.g. a severity score): `pb.associate_unmix(inp, fractions, z)`
gives each pair's change over the range of `z` with an interval.

## Limits

* **Small cell types are not resolved.** A type with a few percent of the reads whose share barely varies
  across samples gets a wide interval and no call. This is what the bulk can support, not a failure of
  the fit. Power rises with more samples, more variation in the cell mix and a reference from the same
  tissue and platform.
* **A cell type missing from the reference gives wrong answers.** Its signal is absorbed by the types that are
  present. Make sure the reference covers the tissue.
* **The reference profile is the atlas's average cell of each type.** Build it from healthy donors, so
  activity reads as "relative to healthy". Merge activation-state clusters into their parent type.
* **Real bulk with a single-cell reference** differs by a per-gene platform factor. Run
  `pb.correct_platform(bulk, ref)` before `prepare_inputs`. It estimates one offset per gene from the study
  bulk, so it cannot absorb a treatment effect. Read fractions from corrected bulk as relative between
  samples. Array platforms (microarray) are not supported by a sequencing reference.
* The causal reading needs a randomised (or ignorable given the covariates) treatment. Otherwise effects are
  adjusted associations; report `robustness`.
* With more than ~20 cell types, estimate fine fractions with `prepare_inputs(bulk, ref_fine, None)` and
  programs on a broad (level-1) reference.

## Comparing with other methods

`program2cell.compare` runs the methods compared in the paper on the same inputs, and scores them against a
known truth:

| Method | Runs via | Needs |
|---|---|---|
| `naive_two_step`, `reallocation` (NNLS fractions) | Python | nothing |
| `instaprism` | `Rscript` | R with InstaPrism |
| `cibersort` | `Rscript` | the CIBERSORT R script (v1.02) from Stanford (licence forbids redistribution: download it to `src/program2cell/compare/R/CIBERSORT.R`) |
| `toast`, `tca`, `bmind`, `enigma` (cell-type-specific DE -> program effects) | `Rscript` | Bioconductor TOAST, CRAN TCA, GitHub randel/MIND, GitHub WWXkenmo/ENIGMA |

Set `PALM_RSCRIPT` if `Rscript` is not on PATH (`PALM_BMIND_CORES` for bMIND's cores). Missing software is
reported and the method skipped.

## Layout

```
src/program2cell/
  core/        equations (forward model), data (reference, gene selection), realloc, calibrate, unmix
               (leakage operator, unmixing, design check), platform, pseudobulk, sim
  bayes/       PALM in NumPyro: model, fit (VI start + NUTS), twostage (run_palm_fast), diagnostics
  deconvolution.py  program_deconvolution (freeze v5)    causal.py  estimator weights, decomposition, robustness
  associate.py      association with a sample variable   compare/   competing methods and scoring
reproduce/     scripts behind the paper's numbers (see reproduce/README.md)
tests/         unit and end-to-end tests
```
