# program2cell – program activity in cell types from bulk RNA-seq

program2cell estimates, from bulk RNA-seq and a single-cell reference, how active known gene programs
(e.g. [PROGENy][] pathways) are inside each cell type, together with cell-type fractions.
For treated vs control samples (or any two groups) it estimates each program's change per cell type, with an
interval and a call, and splits a bulk program change into the part from cells responding and the part from
the cell mix changing.

Its core model is **PALM**, a Bayesian model of each sample's cell mix fitted with NUTS in [NumPyro][]
(or its fast approximation, PALM-lite). Per-cell-type changes come from a calibrated estimator (freeze v5)
that undoes spillover between cell types, so every estimate comes with an interval checked against a known
answer. The paper's results use PALM-lite fractions (`engine="lite"`, about 2.5 s per sample for the whole
pipeline); the full Bayesian fit is optional and needs convergence checks (`docs/method.md`, stage A).

This repository contains the final method only (freeze v5, the version evaluated in the paper) and the scripts
that reproduce the paper's numbers (`reproduce/`).

## Installation

```bash
git clone <repository-url> program2cell
cd program2cell
pip install -r requirements-lock.txt      # exact versions behind the paper (Python 3.12)
pip install -e ".[sc,progeny]"
```

Python 3.10 or newer also works without the lock file (`pip install -e ".[sc,progeny]"`). Newer or older
versions of JAX, NumPy, SciPy or pandas give the same conclusions but not bit-identical intervals; with the lock
file the held-out results are reproduced exactly. For an NVIDIA GPU add `pip install "jax[cuda12]"`.

## Usage

```python
import program2cell as pb

pb.configure_compute("cpu", precision="float64")
ref = pb.from_anndata(adata, "cell_type", "donor_id")                   # single-cell reference, raw counts
programs = pb.load_programs("progeny.csv")                               # columns: program, gene, weight
inputs = pb.prepare_inputs(bulk, ref, programs, treatment=condition)     # bulk: genes x samples, raw counts

# calibration set: pseudo-bulk of reference donors who are NOT in the bulk
table = pb.core.PseudobulkTable.from_h5ad("ref_pseudobulk.h5ad")         # reproduce/build_pseudobulk_from_cells.py
cal = pb.calibration_from_table(table, exclude_donors=bulk_donors, cell_types=inputs.cell_types,
                                genes=inputs.genes, G=inputs.Gmat)

res = pb.program_deconvolution(inputs, cal, engine="lite")               # freeze v5 (estimator="v5")
res.table()          # effect, interval, call and robustness value per cell type and program
res.table("activity")   # calibrated activity per sample, cell type and program
```

The paper's results use exactly the call above (PALM-lite fractions). Optionally, fit the full Bayesian model
and pass its posterior fraction draws; check its convergence diagnostics, and expect hours on large studies:

```python
fit = pb.run_palm_fast(inputs, likelihood="nb", activity="common", use_m=False)
res = pb.program_deconvolution(inputs, cal, fraction_draws=fit.draws["pi"][::20])
```

See the [user guide][] for inputs, options and known limits, [the method in plain words][method] for how it
works, `docs/results.md` for every number in the paper, and `notebooks/program2cell_real_data.ipynb` for a full
example (section 6 is the reported method).

### Settings

| Goal | Settings | Time (50 samples) |
|---|---|---|
| **Effects you will report (default)** | `estimator="v5"` | minutes |
| Screening | `estimator="diff"` (calibrated reallocation only; effects can leak between cell types under a strong shared response) | seconds |
| Paired / repeated samples | `groups=donor_ids` (within-donor effects; whole donors resampled) | — |
| Observational (e.g. disease vs healthy) | `covariates=X` (adjusted associations, not causal; report `robustness`) | — |
| Composition vs cell response | `decompose=True` | + seconds |
| Strict calls | `calls="bh"` (Benjamini-Hochberg over the study's pairs at `fdr=0.10`) | — |
| Real bulk with a single-cell reference | `bulk = pb.correct_platform(bulk, ref)` before `prepare_inputs` | + seconds |
| Fractions from another method | `fractions=...` (read fractions; `compare.methods.to_modelled_read_fractions`) or `frac_fn=method` | — |
| A sample variable instead of two groups | `pb.associate_unmix(inputs, fractions, z)` | minutes |

`level` (default 0.9) sets the interval level; `n_sim` (default 10) the number of cohorts the design check
simulates.

Always:
- Use `pb.configure_compute(..., precision="float64")` for real data.
- Pass known confounders (batch, sex, age) as `covariates`.
- Keep the bulk donors out of the calibration set.

**What the effects mean:**
- With a randomised treatment, an effect is the causal effect of the treatment on that program in that cell type.
- Otherwise it is an association within the cell type, adjusted for the covariates.
- In either case the method has checked that the shift sits in that cell type, not in the cell mix or another type.
- Pairs that the bulk cannot resolve get wide intervals and no call (e.g. Kang's B and NK cells: 4% of the reads,
  fractions that barely vary across samples).

## Reproducing the paper

`reproduce/README.md` lists every script, the paper item it produces and its run time. The data folders and
benchmark outputs are found under `PROGRAM2CELL_DATA` (default: this repository).

## Tests

```bash
pytest -m "not slow"   # quick, about 2 minutes
pytest                 # everything, including NUTS fits
```

## Citation

A manuscript is in preparation.

## Licence

MIT (see `LICENSE`).

[PROGENy]: https://saezlab.github.io/progeny/
[NumPyro]: https://num.pyro.ai/
[user guide]: docs/user_guide.md
[method]: docs/method.md
