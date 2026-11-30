#!/bin/bash
# Runtime / scaling (runtime_scaling.py), started when the association held-out lanes finish (clean CPU).
E=/c/Users/duy.pham/AppData/Local/miniforge3/envs/program2cell
export PATH="$E:$E/Library/mingw-w64/bin:$E/Library/usr/bin:$E/Library/bin:$E/Scripts:$E/bin:$PATH"
export PALM_RSCRIPT='C:\Users\duy.pham\AppData\Local\miniforge3\envs\palm-r\Lib\R\bin\x64\Rscript.exe'
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONIOENCODING=utf-8 PALM_BMIND_CORES=4
cd /c/Users/duy.pham/Documents/dev/program2cell
until [ $(grep -l "^DONE" benchmarks/dev/association_heldout_[1-4].log 2>/dev/null | wc -l) -eq 4 ]; do sleep 300; done
echo "START $(date) (commit $(git rev-parse --short HEAD))" >> benchmarks/dev/runtime.log
python scripts/experiments/runtime_scaling.py run >> benchmarks/dev/runtime.log 2>&1
echo "DONE $(date)" >> benchmarks/dev/runtime.log
