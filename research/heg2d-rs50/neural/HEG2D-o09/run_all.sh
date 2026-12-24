#!/bin/bash
cd "$(dirname "$0")"
source ../HEG2D-response/env.sh
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo 1000 > /proc/self/oom_score_adj
for f in strength charge spin allcharge allspin; do
  for rs in 30 40 50; do
    nice -n 19 /workspace/hubbard/venv/bin/python -u sweep.py $f $rs >> logs/${f}_${rs}.log 2>&1
  done
done
echo ALLDONE >> logs/all.log
