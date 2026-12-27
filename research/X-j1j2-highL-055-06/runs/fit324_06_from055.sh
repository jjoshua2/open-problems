#!/bin/bash
cd /workspace/x_j1j2_highL_055_06/work/research/X-j1j2-highL-055-06/code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/workspace/hubbard/venv/bin/python
R=../runs
M=/workspace/x_j1j2_highL_055_06/runmon.sh
$M $R/fit324_06_from055.log nice -n 19 $PY fit.py sq-18x18-0.6 $R/fit324_06_from055.npz sym=1 steps=40 S=2000 seed=4 start=data/18x18_0.55.npz
$M $R/two324_06_from055.log nice -n 19 $PY two.py sq-18x18-0.6 $R/fit324_06_from055.npz $R/two324_06_from055.npz 30
