#!/bin/bash
# Complete the comparison (2026-11-26, after the user asked for it): further cell-type-specific DE / CTS-expression
# competitors on held-out 30-39, same 4 datasets and scoring as TOAST/TCA (heldout_v5_csde.sh): bMIND, ENIGMA;
# BLADE as a per-sample activity method. CIBERSORTx high-resolution needs Docker + a token: not available here.
# METHODS=bmind,enigma DS="mcf_ida mcf_tram kang zhang" LANE=tag bash heldout_v5_csde2.sh
E=/c/Users/duy.pham/AppData/Local/miniforge3/envs/program2cell
export PATH="$E:$E/Library/mingw-w64/bin:$E/Library/usr/bin:$E/Library/bin:$E/Scripts:$E/bin:$PATH"
export PALM_RSCRIPT='C:\Users\duy.pham\AppData\Local\miniforge3\envs\palm-r\Lib\R\bin\x64\Rscript.exe'
export PALM_BLADE_PYTHON='C:\Users\duy.pham\AppData\Local\miniforge3\envs\palm-blade\python.exe'
export OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 PYTHONIOENCODING=utf-8 PALM_BMIND_CORES=${CORES:-3}
export PALM_EST=v5
cd /c/Users/duy.pham/Documents/dev/program2cell
SPLITS=${SPLITS:-30-39}
LOG=benchmarks/dev/heldout_v5_csde2_${LANE:-a}.log
echo "START $(date) $METHODS on $DS $SPLITS (commit $(git rev-parse --short HEAD))" >> $LOG
for ds in $DS; do
  python scripts/dev_bench.py run --dataset $ds --splits $SPLITS --heldout --configs '{}' --competitors $METHODS >> $LOG 2>&1
  python scripts/experiments/practice_vs_palm.py run $ds $SPLITS ${METHODS} >> $LOG 2>&1
done
echo "DONE $(date)" >> $LOG
