#!/bin/bash
# Ablations A1-A4 and robustness Rb1-Rb7 (ANALYSIS_PLAN.md section 7). R2 (LOCO) only.
cd "$(dirname "$0")/.." && . .venv/bin/activate
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
EMB=scvi,tf_sapiens,tf_exemplar; ALL=scvi,tf_sapiens,tf_exemplar,hvg,composition,qc
C="--regimes R2 --n-boot 200"
lane() {
  L=$1; shift
  for cmd in "$@"; do echo "=== [$L] $(date +%T) $cmd"; python scripts/05_run_main.py $cmd $C || echo "!!! FAILED: $cmd"; done
  echo "=== [$L] LANE DONE $(date +%T)"
}
waitblood() { until grep -q "LANE DONE" results/analyses_blood.log 2>/dev/null; do sleep 30; done; }
(waitblood; lane A "blood --features $EMB --per-type 0 --tag abl_overall" \
  "blood --features scvi,tf_sapiens,hvg --k 10 --tag abl_k10" \
  "blood --features scvi,tf_sapiens,hvg --k 20 --tag abl_k20" \
  "blood --features scvi,tf_sapiens,hvg --k 0 --tag abl_kfull" \
  "blood --features hvg --pb-which sum_all --tag abl_allcells" \
  "blood --features $EMB,qc --plus-composition --tag abl_pluscomp" \
  "blood --features $ALL --include-excluded --tag rb_chspc" \
  "blood --features $ALL --drop-collections Asian;eQTL --tag rb_no_ok_aida" \
  "blood --features $ALL --min-age 30 --tag rb_age30" \
  "blood --features $ALL --model lgbm --tag rb_lgbm" ) > results/robust_A.log 2>&1 &
lane B "brain --features $EMB --per-type 0 --tag abl_overall" \
  "lung --features $EMB --per-type 0 --tag abl_overall" \
  "brain --features scvi,tf_sapiens,hvg --k 10 --tag abl_k10" \
  "brain --features scvi,tf_sapiens,hvg --k 20 --tag abl_k20" \
  "brain --features scvi,tf_sapiens,hvg --k 0 --tag abl_kfull" \
  "lung --features scvi,tf_sapiens,hvg --k 10 --tag abl_k10" \
  "lung --features scvi,tf_sapiens,hvg --k 20 --tag abl_k20" \
  "lung --features scvi,tf_sapiens,hvg --k 0 --tag abl_kfull" \
  "brain --features hvg --pb-which sum_all --tag abl_allcells" \
  "lung --features hvg --pb-which sum_all --tag abl_allcells" \
  "brain --features $EMB,qc --plus-composition --tag abl_pluscomp" \
  "lung --features $EMB,qc --plus-composition --tag abl_pluscomp" \
  "brain --features $ALL --all-regions --tag rb_allregions" \
  "brain --features $ALL --max-age-excl 89 --tag rb_lt89" \
  "brain --features $ALL --min-age 30 --tag rb_age30" \
  "lung --features $ALL --min-age 30 --tag rb_age30" \
  "brain --features $ALL --model lgbm --tag rb_lgbm" \
  "lung --features $ALL --model lgbm --tag rb_lgbm" > results/robust_B.log 2>&1 &
wait
