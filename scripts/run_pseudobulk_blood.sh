#!/bin/bash
cd /home/user/aging-research; . .venv/bin/activate; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo 500 > /proc/self/oom_score_adj
echo "$(date +%T) start blood" >> results/run_pseudobulk.log
python scripts/04_pseudobulk.py blood > results/pseudobulk_blood.log 2>&1 && echo "$(date +%T) done blood" >> results/run_pseudobulk.log || echo "$(date +%T) FAIL blood" >> results/run_pseudobulk.log
