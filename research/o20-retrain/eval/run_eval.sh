#!/bin/bash
cd /workspace/o20_init_lock/src_c0732059/research/heg2d-rs50/neural/HEG2D-size
export PATH=/workspace/o20_init_lock/bin:$PATH
source env.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
echo 1000 > /proc/self/oom_score_adj
date; nice -n 19 /workspace/hubbard/venv/bin/python /workspace/o20_init_lock/eval/eval_retrain.py "$@"
date
