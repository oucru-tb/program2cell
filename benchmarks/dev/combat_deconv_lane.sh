#!/bin/bash
# COMBAT real bulk, held-out 30-39: InstaPrism + t-test and BayesPrism + t-test (standard workflow), 2026-12-01
cd /c/Users/duy.pham/Documents/dev/program2cell
export PATH="/c/Users/duy.pham/AppData/Local/miniforge3/envs/program2cell:/c/Users/duy.pham/AppData/Local/miniforge3/envs/program2cell/Library/bin:/c/Users/duy.pham/AppData/Local/miniforge3/envs/program2cell/Scripts:$PATH"
export PYTHONIOENCODING=utf-8 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PALM_RSCRIPT='C:\Users\duy.pham\AppData\Local\miniforge3\envs\palm-r\Lib\R\bin\x64\Rscript.exe'
L=benchmarks/dev/combat_deconv.log
echo "START $(date)" >> $L
python scripts/experiments/combat_practice.py 30-39 >> $L 2>&1
echo "DONE $(date)" >> $L
