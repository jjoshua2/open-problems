#!/bin/bash
# usage: run.sh logname cmd...   runs in joint-cells with env, nice 19, logs with timing
source /workspace/x_joint_3d_high_rs/env.sh
cd /workspace/x_joint_3d_high_rs/repo/research/joint-cells
log=/workspace/x_joint_3d_high_rs/results/$1.log; shift
echo "$(date +%T) start: $* CHAINS=$CHAINS DRAWS=$DRAWS BURN=$BURN" >> $log
( time nice -n 19 $PY "$@" ) >> $log 2>&1
echo "$(date +%T) end rc=$?" >> $log
