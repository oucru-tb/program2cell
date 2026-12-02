"""Copy the final explainer and results file to the release repository, replacing references to
development-only documents (2026-12-02). Usage: python scripts/sync_release_docs.py"""
import re

DEV = "C:/Users/duy.pham/Documents/dev/program2cell/docs/"
REL = "C:/Users/duy.pham/Documents/dev/program2cell-release/docs/"

s = open(DEV + "palm_method_explained.md", encoding="utf-8").read()
head = """definitions are in `method_spec.md` and `model_dag.md`; this file is the explanation. The held-out numbers
are in `heldout_v5_results.md`, the comparison with other tools in `comparison_reanalysis_2026-11-26.md`, the
association test in `association_results.md`.*"""
assert head in s
s = s.replace(head, """definitions are in the code (`program2cell.deconvolution`, `program2cell.bayes`) and `user_guide.md`; this
file is the explanation. Every number, with the script that produces it, is in `results.md`.*""")
s = s.replace("\n(`methods_cut_model.md`).", "")
s = s.replace("`methods_cut_model.md` section 3", "supplementary note 1 of the paper")
s = s.replace("(splits 50–59, 2026-11-30; `association_results.md`)", "(splits 50–59, 2026-11-30; `results.md` section 6)")
s = s.replace("(`ptb_sensitivity_2026-11-25.md`)", "(`results.md` section 10)")
s = s.replace("`runtime_convergence_2026-12-01.md`", "`results.md` sections 8-9")
s = s.replace("(`comparison_reanalysis_2026-11-26.md`)", "(`results.md` sections 1-3)")
s = s.replace("run once; heldout_v5_results.md):", "run once; `results.md` section 1):")
s = s.replace("`benchmarks/dev/bayesprism_ed5.txt`", "`results.md` section 4")
s = s.replace("(`heldout_v5_results.md` reports 0.023\n  with its own averaging)", "(0.023 with another averaging)")
s = s.replace("`benchmarks/dev/release_repro_check.txt`", "`results.md`, reproducibility")
left = re.findall(r"`?[A-Za-z0-9_]+_20\d\d-\d\d-\d\d\.md`?|method_spec\.md|model_dag\.md|heldout_v5_results\.md|"
                  r"association_results\.md|methods_cut_model\.md", s)
assert not left, left
open(REL + "method.md", "w", encoding="utf-8", newline="\n").write(s)

r = open(DEV + "paper1_final_results.md", encoding="utf-8").read()
r = r.replace("# Paper 1 final results (program2cell / PALM v5)", "# Results behind the paper (program2cell / PALM v5)")
r = r.replace("`docs/ptb_sensitivity_2026-11-25.md`, ", "")
r = r.replace("Every number in the manuscript should come from this file.", "Every number in the paper comes from this file.")
assert "FRACTION_TABLE" not in r
r = r.replace("(`benchmarks/dev/release_repro_check.txt`)", "(checked against the development repository's rows)")
r = r.replace("`causal_loop/<ds>__s3?__v5f.json`", "`causal_loop/<ds>__s3?__v5.json` (PALM-lite fractions)")
r = r.replace("Source: `benchmarks/dev/bayesprism_ed5.txt`.", "Sources: `dev_bench.py --competitors bayesprism`, `practice_vs_palm.py`, `matched_fpr.py`, `combat_practice.py`.")
r = r.replace("`docs/tables/paper1/ST5_joint_vs_v5f.txt`", "`docs/tables/paper1/ST5_joint_vs_v5f.txt` (needs the frozen joint rows from the development repository)")
open(REL + "results.md", "w", encoding="utf-8", newline="\n").write(r)
print("ok")
