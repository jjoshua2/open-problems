#!/bin/bash
# direct measurements of the committed Dec-24 two-step states, independent seeds
cd /workspace/x_j1j2_highL_055_06/work/research/X-j1j2-highL-055-06/code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/workspace/hubbard/venv/bin/python
R=../runs
M=/workspace/x_j1j2_highL_055_06/runmon.sh
for d in $LANE; do
  for s in 11 22; do
    $M $R/meas_${d}_s$s.log nice -n 19 $PY measure2.py data/$d.npz 200 $s 32 $R/meas_${d}_s$s.npy
  done
done
