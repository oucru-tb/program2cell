# Paper 1 manuscript (Nature Methods Brief Communication)

| File | Content |
|---|---|
| `main.tex` | Title, abstract (≤70 words), main text (no headings), Fig. 1–2 legends, Online Methods, Data and Code Availability, Extended Data Fig. 1–6 legends |
| `supplementary.tex` | Supplementary Notes 1–12 and Supplementary Tables 1–5 |
| `refs.bib` | References; each entry was checked against PubMed (PMID in the `pmid` field), arXiv or Crossref |
| `make_tables.py` | Writes `tables/*.tex` from the locked result tables in `docs/tables/paper1/` |
| `tables/` | Generated; do not edit by hand |

Figures are read from `docs/figures/paper1/` (`scripts/experiments/paper1_fig1.py`, `paper1_figures.py`).
Every number comes from `docs/paper1_final_results.md`.

## Build

```bash
python paper/make_tables.py            # after any change to the result tables
cd paper
tectonic main.tex                      # tectonic: conda-forge package, env "tex"
tectonic supplementary.tex
```

## Format (Nature Methods content types page, checked 2026-12-02)

- Brief Communication main text 1,200 words (up to 1,600 at editorial discretion), including abstract, references and
  figure legends; abstract ≤70 words, unreferenced; no headings; 2 display items (3 at discretion); Online Methods
  with subheadings.
- Current draft: abstract 69 words, main text about 850 words, 2 figures, 21 references in the main text and
  Methods. Including legends and references it is above 1,200 words; trim, or ask the editor about the
  1,600-word allowance, before submission.

## To fill before submission

Authors and affiliations; author contributions, competing interests, acknowledgements; repository URL and Zenodo
DOI (Code Availability); TB cohort access statement (Data Availability); Reporting Summary.
