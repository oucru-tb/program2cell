#!/bin/bash
# Association section held-out run (association_section_plan.md), splits 50-59, run once. LANE=1..4.
E=/c/Users/duy.pham/AppData/Local/miniforge3/envs/program2cell
export PATH="$E:$E/Library/mingw-w64/bin:$E/Library/usr/bin:$E/Library/bin:$E/Scripts:$E/bin:$PATH"
export PALM_RSCRIPT='C:\Users\duy.pham\AppData\Local\miniforge3\envs\palm-r\Lib\R\bin\x64\Rscript.exe'
export OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 PYTHONIOENCODING=utf-8
cd /c/Users/duy.pham/Documents/dev/program2cell
LOG=benchmarks/dev/association_heldout_$LANE.log
echo "START $(date) lane $LANE (commit $(git rev-parse --short HEAD))" >> $LOG
case $LANE in
  1) python scripts/experiments/single_group.py run mcf_grad_ida 50-59 >> $LOG 2>&1 ;;
  2) python scripts/experiments/single_group.py run mcf_grad_tram 50-59 >> $LOG 2>&1 ;;
  3) python scripts/experiments/single_group.py run combat_covid 50-54 >> $LOG 2>&1 ;;
  4) python scripts/experiments/single_group.py run combat_covid 55-59 >> $LOG 2>&1 ;;
esac
echo "DONE $(date)" >> $LOG
