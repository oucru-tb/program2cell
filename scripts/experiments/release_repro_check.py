"""Check that the release repository reproduces the development v5f rows (2026-12-02).
Runs release reproduce/causal_loop.py (PALM-lite fractions, estimator v5) on Kang split 30 into a scratch folder and
compares effects, interval ends and calls with benchmarks/dev/causal_loop/kang__s30__v5f.json.
Usage: python release_repro_check.py SCRATCH_DIR  -> benchmarks/dev/release_repro_check.txt"""
import glob, json, os, sys, time
import numpy as np
DEV = "C:/Users/duy.pham/Documents/dev/program2cell"
REL = "C:/Users/duy.pham/Documents/dev/program2cell-release"
os.environ["PROGRAM2CELL_DATA"] = DEV
sys.path.insert(0, os.path.join(REL, "reproduce")); sys.path.insert(0, os.path.join(REL, "src"))
import causal_loop as cl
import program2cell as pb
cl.OUT = sys.argv[1]
cl.run(["kang"], [30], ["v5"])
a = json.load(open(glob.glob(os.path.join(cl.OUT, "kang__s30__v5.json"))[0]))["arrays"]
b = json.load(open(os.path.join(DEV, "benchmarks", "dev", "causal_loop", "kang__s30__v5f.json")))["arrays"]
lines = ["Release reproducibility check, %s" % time.strftime("%Y-%m-%d %H:%M"),
         "release package: %s (%s)" % (pb.__file__, getattr(pb, "__version__", "?")),
         "release reproduce/causal_loop.py, Kang split 30, estimator v5 (PALM-lite) vs dev kang__s30__v5f.json"]
for k in ("effects", "lo", "hi"):
    lines.append("  max |diff| %-7s %.2e" % (k, np.abs(np.asarray(a[k], float) - np.asarray(b[k], float)).max()))
lines.append("  calls identical: %s" % bool((np.asarray(a["calls"]) == np.asarray(b["calls"])).all()))
txt = "\n".join(lines) + "\n"
open(os.path.join(DEV, "benchmarks", "dev", "release_repro_check.txt"), "w").write(txt)
print(txt)
