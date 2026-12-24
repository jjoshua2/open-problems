#!/bin/bash
source /workspace/x_joint_2d_span/env.sh
export JAX_PLATFORMS=cpu NE=$1 RS=$2
cd /workspace/x_joint_2d_span/scripts
nohup setsid nice -n 19 bash -c 'echo 1000 > /proc/self/oom_score_adj; exec env "$@"' _ /workspace/hubbard/venv/bin/python -u crowd2.py "${@:3}" > /workspace/x_joint_2d_span/results/crowd_span18_$1at$2.log 2>&1 &
