#!/bin/bash
# sequential independent checks of the three sc_38 states: uniform (30,720 samples), crowded 0.3 and 0.15
cd /workspace/x_dense_3d_14_38/repo/research/x-dense-3d-14-38
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo 1000 > /proc/self/oom_score_adj
for s in 0.5 1 2; do
  nice -n 19 /workspace/hubbard/venv/bin/python evaluate.py snap/r38_${s}_final.npz 38 $s 0.05 101 256 120 uniform checks/eval_38_${s}_uniform.json > checks/eval_38_${s}_uniform.log 2>&1
  nice -n 19 /workspace/hubbard/venv/bin/python evaluate.py snap/r38_${s}_final.npz 38 $s 0.05 102 256 60 crowd:0.3 checks/eval_38_${s}_crowd03.json > checks/eval_38_${s}_crowd03.log 2>&1
  nice -n 19 /workspace/hubbard/venv/bin/python evaluate.py snap/r38_${s}_final.npz 38 $s 0.05 103 256 60 crowd:0.15 checks/eval_38_${s}_crowd015.json > checks/eval_38_${s}_crowd015.log 2>&1
  echo done $s $(date)
done
echo ALLDONE
