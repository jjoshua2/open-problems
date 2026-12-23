#!/bin/bash
# usage: run.sh dmc.py args...   (use absolute --out paths)
cd /workspace/o33_14_rs90/wt/research/heg-periodic-fields
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
echo 1000 > /proc/self/oom_score_adj
exec nice -n 19 /workspace/hubbard/venv/bin/python -u /workspace/o33_14_rs90/dmc.py "$@"
