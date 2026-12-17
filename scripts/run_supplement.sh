#!/bin/bash
# Sensitivity analyses requested in review: tuned learning curves and the lung within-collection probe.
cd "$(dirname "$0")/.." && . .venv/bin/activate
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
( python scripts/07_within_collection.py lung; python scripts/09b_learning_curve_tuned.py brain scvi,tf_sapiens,hvg; echo "=== LANE DONE" ) > results/supp_a.log 2>&1 &
( python scripts/09b_learning_curve_tuned.py blood scvi,tf_sapiens,hvg; echo "=== LANE DONE" ) > results/supp_b.log 2>&1 &
wait
