#!/bin/bash
cd /workspace/x_j1j2_highL_055_06/work/research/X-j1j2-highL-055-06/code
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu
PY=/workspace/hubbard/venv/bin/python
R=../runs
M=/workspace/x_j1j2_highL_055_06/runmon.sh
case $1 in
 bcs) $M $R/fit324_06_bcs.log nice -n 19 $PY fit.py sq-18x18-0.6 $R/fit324_06_bcs.npz init=bcs sym=1 steps=120 S=2000 seed=1
      $M $R/two324_06_bcs.log nice -n 19 $PY two.py sq-18x18-0.6 $R/fit324_06_bcs.npz $R/two324_06_bcs.npz 30 ;;
 x256) $M $R/fit324_06_x196.log nice -n 19 $PY fit.py sq-18x18-0.6 $R/fit324_06_x196.npz sym=1 steps=60 S=2000 seed=3 start=$R/host324_from256_06.npz
      $M $R/two324_06_x256.log nice -n 19 $PY two.py sq-18x18-0.6 $R/fit324_06_x196.npz $R/two324_06_x196.npz 30 ;;
esac
