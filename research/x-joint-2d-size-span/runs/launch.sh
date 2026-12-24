#!/bin/bash
# usage: launch.sh name cmd...
source /workspace/x_joint_2d_span/env.sh
export SEQ=1 JAX_PLATFORMS=cpu
n=$1; shift
cd /workspace/x_joint_2d_span/repo/research/joint-cells
nohup setsid nice -n 19 bash -c 'echo 1000 > /proc/self/oom_score_adj; exec env "$@"' _ "$@" > /workspace/x_joint_2d_span/results/$n.log 2>&1 &
echo started $n $!
