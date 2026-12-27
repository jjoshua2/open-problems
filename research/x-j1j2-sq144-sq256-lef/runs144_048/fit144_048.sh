#!/bin/bash
cd /workspace/x_j1j2_sq144/work/research/x-j1j2-sq144-sq256-lef/code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu
PY=/workspace/hubbard/venv/bin/python
R=/workspace/x_j1j2_sq144/runs144_048
mkdir -p $R
/workspace/x_j1j2_sq144/runmon.sh $R/fit144_048.log nice -n 19 $PY fit.py sq-12x12-0.48 $R/fit144_048.npz init=bcs sym=1 steps=160 S=2000 seed=1
/workspace/x_j1j2_sq144/runmon.sh $R/fit144_048b.log nice -n 19 $PY fit.py sq-12x12-0.48 $R/fit144_048b.npz init=bcs sym=1 steps=120 S=2000 seed=2 start=$R/fit144_048.npz
/workspace/x_j1j2_sq144/runmon.sh $R/two144_048.log nice -n 19 $PY two.py sq-12x12-0.48 $R/fit144_048.npz $R/two144_048.npz 40
/workspace/x_j1j2_sq144/runmon.sh $R/two144_048b.log nice -n 19 $PY two.py sq-12x12-0.48 $R/fit144_048b.npz $R/two144_048b.npz 40
