#!/bin/bash
# check54.sh rs state tag : independent VMC uniform (seed 101, 256x120), crowded 0.3 (102, 256x60), crowded 0.15 (103, 256x60)
cd /workspace/x_sc54_dense/repo/research/x-sc54-dense-records
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
echo 1000 > /proc/self/oom_score_adj
rs=$1; st=$2; tag=$3
nice -n 19 /workspace/hubbard/venv/bin/python evaluate.py $st 54 $rs 0.05 101 256 120 uniform checks/eval_${tag}_uniform.json > checks/eval_${tag}_uniform.log 2>&1
nice -n 19 /workspace/hubbard/venv/bin/python evaluate.py $st 54 $rs 0.05 102 256 60 crowd:0.3 checks/eval_${tag}_crowd03.json > checks/eval_${tag}_crowd03.log 2>&1
nice -n 19 /workspace/hubbard/venv/bin/python evaluate.py $st 54 $rs 0.05 103 256 60 crowd:0.15 checks/eval_${tag}_crowd015.json > checks/eval_${tag}_crowd015.log 2>&1
echo CHECKDONE $tag $(date)
