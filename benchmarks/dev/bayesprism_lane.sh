#!/bin/bash
# BayesPrism held-out 30-39 on 5 core datasets (2026-12-01, reviewer pre-emption; same inputs as InstaPrism)
cd /c/Users/duy.pham/Documents/dev/program2cell
export PATH="/c/Users/duy.pham/AppData/Local/miniforge3/envs/program2cell:/c/Users/duy.pham/AppData/Local/miniforge3/envs/program2cell/Library/bin:/c/Users/duy.pham/AppData/Local/miniforge3/envs/program2cell/Scripts:$PATH"
export PYTHONIOENCODING=utf-8 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PALM_RSCRIPT='C:\Users\duy.pham\AppData\Local\miniforge3\envs\palm-r\Lib\R\bin\x64\Rscript.exe'
L=benchmarks/dev/bayesprism_heldout.log
echo "START $(date)" >> $L
for d in kang mcf_ida mcf_tram zhang tahoe_tram; do
  python scripts/dev_bench.py run --dataset $d --splits 30-39 --heldout --configs '{}' --competitors bayesprism >> $L 2>&1
done
echo "DONE $(date)" >> $L
