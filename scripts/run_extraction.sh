#!/bin/bash
# Resumable extraction driver: runs each job unless its output exists; waits for an identical job already running.
cd /home/user/aging-research; . .venv/bin/activate
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
log=results/run_extraction.log
run() { # $1=output file, rest=command
  out=$1; shift
  while pgrep -f "$*" >/dev/null; do sleep 30; done
  if [ -s "$out" ]; then echo "$(date +%T) skip $out" >>$log; return; fi
  echo "$(date +%T) start $*" >>$log
  "$@" > "results/$(basename $out .npz).log" 2>&1 && echo "$(date +%T) done $out" >>$log || echo "$(date +%T) FAIL $out" >>$log
}
# pseudobulk and embedding streams in parallel (2 lanes)
(
  for t in lung brain blood; do run features/pseudobulk_$t.npz python scripts/04_pseudobulk.py $t; done
) &
(
  for e in tf_sapiens tf_exemplar; do for t in lung brain blood; do run features/emb_${e}_$t.npz python scripts/03_fetch_embeddings.py $t $e; done; done
  [ -s data/gf_map_blood.parquet ] || { echo "$(date +%T) start gfmap" >>$log; python scripts/03b_geneformer_map.py lung brain blood > results/gf_map.log 2>&1; }
  for t in lung brain blood; do run features/emb_geneformer_$t.npz python scripts/03_fetch_embeddings.py $t geneformer; done
) &
wait; echo "$(date +%T) ALL DONE" >>$log
