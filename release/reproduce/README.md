# Reproducing the paper

Every number in the paper comes from the scripts in this folder, run with the package in this repository
(freeze v5) and the versions in `requirements-lock.txt`. With those versions the held-out results are reproduced
exactly (effects and intervals to < 1e-10, identical calls).

**Paths.** Scripts read data from and write results to `PROGRAM2CELL_DATA` (default: the repository root):
`data/` (inputs), `benchmarks/dev/<analysis>/` (outputs), `results/ptb/`, `docs/figures/paper1/`. Every run
writes one file per dataset x split x method and skips files that exist, so it is safe to restart.

**External tools** (for the comparison only): R with InstaPrism, BayesPrism 2.2, TOAST, TCA, MIND (bMIND) and ENIGMA;
`PALM_RSCRIPT` points to `Rscript` (see `docs/user_guide.md`, "Comparing with other methods").

**Splits.** Benchmarks split the donors at random by `seed = split`. Splits 0-9 were used for development.
The frozen method was evaluated once on splits 30-39 (2026-11-17), and the association section on splits 50-59
(2026-11-30). Each decision rule was written before those splits were run.

**Fractions.** All reported PALM results use PALM-lite fractions (2026-12-01). The frozen v5 runs on Kang, Zhang
and McFarland had used joint NB fits that turned out not to have converged in their nuisance parameters; the
switch to PALM-lite on those four datasets is a declared post-hoc change of the fraction engine (same estimator).
`causal_loop.py` here always uses PALM-lite; it reproduces the paper's rows exactly.

## 1. Data

| Script | Dataset | Source | Output |
|---|---|---|---|
| `build_kang.py` | Kang 2018 IFN-β PBMC (8 donors) | pertpy | `data/kang/kang_pseudobulk.h5ad` |
| `build_zhang.py` | Zhang 2021 TNBC blood, paclitaxel ± atezolizumab | pertpy | `data/pert/zhang_blood_pseudobulk.h5ad` |
| `build_mcfarland.py` | McFarland 2020 MIX-Seq, idasanutlin and trametinib (6 lines); `MIX_VARIANT=gradient` for the association section | pertpy | `data/pert/mcfarland_mix*.h5ad` |
| `build_tahoe.py` | Tahoe-100M plate 3 (9 lines; `TAHOE_SET=x` for the strong-dose set) | Arc Virtual Cell Atlas | `data/tahoe/tahoe_mix*.h5ad` |
| `fetch_parse.py`, `build_parse.py` | Parse 10M PBMC cytokines (12 donors, 9 cytokines + PBS) | Parse Biosciences | `data/parse/parse_pseudobulk.h5ad` |
| `build_combat.py` | COMBAT whole-blood bulk paired with single-cell data (Cell 2022) | Zenodo 6120249 | `data/combat/` |
| `build_ptb.py`, `build_reactome_programs.py` | In-house pulmonary TB whole-blood bulk (controlled access); Reactome immune programs | in-house; Reactome (CC0) | `data/ptb/`, `data/reactome_immune6.csv` |
| `build_pseudobulk_from_cells.py` | any single-cell h5ad -> donor x cell-type pseudo-bulk table | — | `*.h5ad` |

## 2. Analyses -> paper items

| Script (command) | Paper item | Run time (one core-group of 3-4 threads) |
|---|---|---|
| `dev_bench.py run --dataset D --splits 30-39 --heldout --competitors instaprism,cibersort` | benchmark splits and competitor fractions / activity for every dataset (`--configs joint` adds the optional joint NB fit, not reported) | ~1-5 min per dataset x split |
| `dev_bench.py run --dataset D --splits 30-39 --heldout --competitors bayesprism` (D = kang, mcf_ida, mcf_tram, zhang, tahoe_tram) | BayesPrism vs InstaPrism (ED 5) | ~21 min per split (median, 4 cores) |
| `causal_loop.py run D 30-39 v5`; `causal_loop.py summary heldout5` | Fig. 2c (coverage), null-call rate and power of PALM per dataset; Extended Data per-dataset table | ~1-3 min per dataset x split |
| `practice_vs_palm.py run D 30-39`; `practice_vs_palm.py summary heldout5` (`PALM_EST=v5`) | Fig. 2a-b, current practice (InstaPrism / CIBERSORT / NNLS / bulk score + t-test) and cell-type-specific DE tools (TOAST, TCA, bMIND, ENIGMA + ULM), PALM module on other fractions | seconds (practice); minutes to ~1 h per run (bMIND, ENIGMA) |
| `matched_fpr.py run 30-39`; `matched_fpr.py summary` | power at a matched false-call rate (oracle thresholds; Fig. 2b, ED 3) | ~5 s per split |
| `combat_v5.py 30-39`; `combat_v5.py summary 30-39` | Fig. 2d, COMBAT real bulk: PALM calls, wrong-sign calls, within-program r | ~5 min per split |
| `combat_practice.py 30-39`; `combat_practice.py summary 30-39` | Fig. 2d, COMBAT real bulk: cell-type-specific DE tools and the standard workflow (InstaPrism / BayesPrism + t-test) | ~10-60 min per split |
| `combat_story.py` | Fig. 2d, COMBAT finding: per cell type x program recurrence across splits (interferon called in every type by other workflows; CD14 monocyte NF-κB / TNFα) | seconds |
| `noncall_informative.py` | informative non-calls (share of non-calls ruling out a change >= 0.1 / 0.2) | seconds |
| `call_outcomes.py` | what PALM's calls are against the truth (call shares, wrong-sign calls, share of true changes called) | seconds |
| `single_group.py run DATASET 50-59`; `association_compare.py` | Association section (PALM unmixing along a sample variable vs InstaPrism + correlation and InstaPrism + GSVA + Spearman), decision rule of `docs/association_section_plan.md` | ~2 h (McFarland) to ~6 h (COMBAT) per 10 splits |
| `run_ptb.py` (`CMP=cmp2 COV=batch OFFSET=anchored REF=combat PROG=immune_reactome_innate5`); `ptb_spike.py` (`SCALE=...` or `SINGLE=type:program:size`) | PTB application and its spike-in power check (Extended Data); `LEVEL=0.80` / `0.67` for the post-hoc level sensitivity | ~10 min per run |
| `runtime_scaling.py run`; `runtime_scaling.py summary` | run time and scaling (N = 50-1000 samples; software summary) | hours (N = 1000) |
| `paper1_figures.py` | Fig. 2 (a-e) and Extended Data figures 1-6 from the outputs above | seconds |
| `fraction_accuracy.py run 30-39`; `fraction_accuracy.py summary` | fraction accuracy per dataset (ST 3) | ~10 min |
| `paper1_tables.py` | Supplementary tables ST1, ST1b (per pipeline), ST2 (association), ST3 (fractions), ST4 (run time), ST5 (joint vs PALM-lite; needs the frozen joint rows) | seconds |

Datasets `D` of the held-out benchmark (13): `kang`, `zhang`, `mcf_ida`, `mcf_tram`, `tahoe_tram`, `tahoe_gem`,
`tahoe_rmc`, `tahoe_enc`, `parse_ifng`, `parse_ifnb`, `parse_tnf`, `parse_gmcsf`, `parse_il4`. Transport set
(never used in development; descriptive): `parse_ifna`, `parse_il10`, `parse_il1b`, `parse_il6`, `tahoe_afa`,
`tahoe_alp`, `tahoe_bor`, `tahoe_evr`, `tahoe_ptx`.

Order: data -> `dev_bench.py` (fractions and competitors) -> `causal_loop.py` (PALM) -> `practice_vs_palm.py`
-> `matched_fpr.py`; COMBAT and the association section are independent of the rest; `paper1_figures.py` last.

Helpers: `combat_common.py` (COMBAT folder, cell types, paired platform offsets).
