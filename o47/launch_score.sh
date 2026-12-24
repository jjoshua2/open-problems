#!/bin/bash
# usage: launch_score.sh rundir
cd /workspace/o47_marginal_start
export T=../HEG2D-transfer C=../HEG2D-density B=../HEG2D-balance/balance E=../HEG2D-expansion S=../HEG2D-curvature
export PATH=/workspace/o47_marginal_start/bin:$PATH
nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu \
  /workspace/hubbard/venv/bin/python score_runs.py --rundir $1 --stride 2 --max-wall-s 2400 >> $1_score.log 2>&1
