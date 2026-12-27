#!/bin/bash
cd /workspace/x_j1j2_sq144/work/research/x-j1j2-sq144-sq256-lef/code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu
PY=/workspace/hubbard/venv/bin/python
R=/workspace/x_j1j2_sq144/runs100
mkdir -p $R
/workspace/x_j1j2_sq144/runmon.sh $R/fit100_06.log nice -n 19 $PY fit.py sq-10x10-0.6 $R/fit100_06.npz init=bcs sym=1 steps=160 S=2000 seed=1
/workspace/x_j1j2_sq144/runmon.sh $R/fit100_06b.log nice -n 19 $PY fit.py sq-10x10-0.6 $R/fit100_06b.npz init=bcs sym=1 steps=120 S=2000 seed=2 start=$R/fit100_06.npz
/workspace/x_j1j2_sq144/runmon.sh $R/two100_06.log nice -n 19 $PY two.py sq-10x10-0.6 $R/fit100_06.npz $R/two100_06.npz 40
/workspace/x_j1j2_sq144/runmon.sh $R/two100_06b.log nice -n 19 $PY two.py sq-10x10-0.6 $R/fit100_06b.npz $R/two100_06b.npz 40
