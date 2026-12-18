#!/bin/bash
# Runs the pseudobulk-dependent analyses in two lanes (brain, blood).
cd "$(dirname "$0")/.." && . .venv/bin/activate
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
lane() {
  T=$1; shift
  for cmd in "$@"; do
    echo "=== [$T] $(date +%T) $cmd"
    python $cmd || echo "!!! FAILED: $cmd"
  done
  echo "=== [$T] LANE DONE $(date +%T)"
}
lane brain "scripts/05_run_main.py brain --features hvg,randproj --tag main" \
  "scripts/11_permutation.py brain hvg,randproj" \
  "scripts/07_within_collection.py brain hvg" \
  "scripts/06_cell_level.py brain hvg" \
  "scripts/10_geneformer.py brain" \
  "scripts/09_learning_curve.py brain scvi,tf_sapiens,hvg,composition" > results/analyses_brain.log 2>&1 &
lane blood "scripts/05_run_main.py blood --features hvg,randproj --tag main" \
  "scripts/11_permutation.py blood hvg,randproj" \
  "scripts/07_within_collection.py blood hvg" \
  "scripts/06_cell_level.py blood hvg" \
  "scripts/08_transfer.py hvg,tf_exemplar" \
  "scripts/10_geneformer.py blood" \
  "scripts/09_learning_curve.py blood scvi,tf_sapiens,hvg,composition" > results/analyses_blood.log 2>&1 &
wait
