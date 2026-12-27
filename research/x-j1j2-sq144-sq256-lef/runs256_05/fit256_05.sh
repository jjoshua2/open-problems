#!/bin/bash
cd /workspace/x_j1j2_sq144/work/research/x-j1j2-sq144-sq256-lef/code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu
PY=/workspace/hubbard/venv/bin/python
R=/workspace/x_j1j2_sq144/runs256_05
mkdir -p $R
/workspace/x_j1j2_sq144/runmon.sh $R/fit256_05.log nice -n 19 $PY fit.py sq-16x16-0.5 $R/fit256_05.npz init=bcs sym=1 steps=160 S=2000 seed=1
/workspace/x_j1j2_sq144/runmon.sh $R/fit256_05b.log nice -n 19 $PY fit.py sq-16x16-0.5 $R/fit256_05b.npz init=bcs sym=1 steps=120 S=2000 seed=2 start=$R/fit256_05.npz
/workspace/x_j1j2_sq144/runmon.sh $R/two256_05.log nice -n 19 $PY two.py sq-16x16-0.5 $R/fit256_05.npz $R/two256_05.npz 40
/workspace/x_j1j2_sq144/runmon.sh $R/two256_05b.log nice -n 19 $PY two.py sq-16x16-0.5 $R/fit256_05b.npz $R/two256_05b.npz 40
