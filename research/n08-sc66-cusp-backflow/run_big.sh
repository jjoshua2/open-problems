#!/bin/bash
echo 1000 > /proc/self/oom_score_adj
cd /workspace/n08_sc66_cusp/wt/research/n08-sc66-cusp-backflow
export CHUNK=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
exec nice -n 19 /workspace/hubbard/venv/bin/python -u refit_big.py 5 128 10 3e-4
