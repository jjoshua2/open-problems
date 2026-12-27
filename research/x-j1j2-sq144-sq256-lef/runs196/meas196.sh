#!/bin/bash
cd /workspace/x_j1j2_sq144/work/research/x-j1j2-sq144-sq256-lef/code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/workspace/hubbard/venv/bin/python
R=/workspace/x_j1j2_sq144/runs196
/workspace/x_j1j2_sq144/runmon.sh $R/two196_06a.log nice -n 19 $PY two.py sq-14x14-0.6 $R/fit196_06.npz $R/two196_06a.npz 40
for s in 11 22; do
  /workspace/x_j1j2_sq144/runmon.sh $R/meas196_06_s$s.log nice -n 19 $PY measure2.py $R/two196_06.npz 200 $s 32 $R/meas196_06_s$s.npy &
done
wait
