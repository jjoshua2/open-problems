#!/bin/bash
# train_slow.sh rs start out rounds terms : as train.sh but damped steps (RATE 0.3, CAP 0.05) for stage 2 with three-electron terms; resumes out if it exists
cd /workspace/x_sc54_dense/repo/research/x-sc54-dense-records
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
echo 1000 > /proc/self/oom_score_adj
rs=$1; st=$2; out=$3; rounds=$4; terms=$5
M=""; [ -f $out ] && M=MORE=1
env $M RATE=0.3 CAP=0.05 nice -n 19 /workspace/hubbard/venv/bin/python refit.py $st $out 54 $rs $rounds 0.05 "$terms" 256 64 >> ${out%.npz}.log 2>&1
echo TRAINED $out $(date)
