#!/bin/bash
# eval_more.sh rs state tag seed draws start : one independent VMC block, output checks/eval_<tag>_<start>_<seed>.json
cd /workspace/x_sc54_dense/repo/research/x-sc54-dense-records
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
echo 1000 > /proc/self/oom_score_adj
rs=$1; st=$2; tag=$3; seed=$4; draws=$5; start=$6; s=$(echo $start | tr ':' '_')
nice -n 19 /workspace/hubbard/venv/bin/python evaluate.py $st 54 $rs 0.05 $seed 256 $draws $start checks/eval_${tag}_${s}_${seed}.json > checks/eval_${tag}_${s}_${seed}.log 2>&1
echo EVALDONE $tag $start $seed $(date)
