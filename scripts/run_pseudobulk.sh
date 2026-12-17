#!/bin/bash
cd /home/user/aging-research; . .venv/bin/activate; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for t in brain blood; do
  [ -s features/pseudobulk_$t.npz ] && continue
  echo "$(date +%T) start $t" >> results/run_pseudobulk.log
  python scripts/04_pseudobulk.py $t > results/pseudobulk_$t.log 2>&1 && echo "$(date +%T) done $t" >> results/run_pseudobulk.log || echo "$(date +%T) FAIL $t" >> results/run_pseudobulk.log
done
