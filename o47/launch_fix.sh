#!/bin/bash
# usage: launch_fix.sh family start seed outdir step maxwall [resume-blocks]
cd /workspace/o47_marginal_start
export T=../HEG2D-transfer C=../HEG2D-density B=../HEG2D-balance/balance E=../HEG2D-expansion S=../HEG2D-curvature
export PATH=/workspace/o47_marginal_start/bin:$PATH
f=$1; s=$2; seed=$3; out=$4; step=$5; wall=$6; blocks=${7:-400}
nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu \
  /workspace/hubbard/venv/bin/python sampler.py --family $f --start $s --outdir $out --chains 8 --blocks $blocks --records-per-block 10 --steps-per-record 4 --seed $seed --step $step --adapt-blocks 0 --max-wall-s $wall >> $out.log 2>&1
