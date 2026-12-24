#!/bin/bash
# crowd.sh rs ckpt : crowded starts 0.3 and 0.15 of the box (15,360 samples each)
cd /workspace/x_sc14_very_dense/repo/research/x-sc14-very-dense
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo 1000 > /proc/self/oom_score_adj
rs=$1; ck=$2
nice -n 19 /workspace/hubbard/venv/bin/python evaluate.py $ck 14 $rs 0.05 43 256 60 crowd:0.3 checks/eval_${rs}_crowd03.json > checks/eval_${rs}_crowd03.log 2>&1
nice -n 19 /workspace/hubbard/venv/bin/python evaluate.py $ck 14 $rs 0.05 44 256 60 crowd:0.15 checks/eval_${rs}_crowd015.json > checks/eval_${rs}_crowd015.log 2>&1
echo CROWD $rs $(date)
