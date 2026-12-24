#!/bin/bash
# launch.sh rs tag params start seed nblocks
echo 1000 > /proc/self/oom_score_adj
cd /workspace/n08_sc66_cusp
export WARM=${WARM:-45}
nohup nice -n 19 /workspace/hubbard/venv/bin/python -u vmc.py $1 $2 $3 $4 $5 32 4 ${6:-40} > runs/log_rs$1_$2_$4.txt 2>&1 &
