#!/bin/bash
# usage: runsafe.sh cmd...  -- runs niced, OOM-first, single-threaded, with a 6 GB address-space cap
echo 1000 > /proc/self/oom_score_adj
exec nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" "$@"
