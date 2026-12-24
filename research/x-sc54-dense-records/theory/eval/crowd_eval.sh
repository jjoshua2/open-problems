#!/bin/bash
# crowd_eval.sh rs n seed crowd : theory state energy, walkers started uniformly (crowd 0) or inside a box of edge crowd*L (CROWD env)
cd /workspace/x_sc54_dense/theory_eval
export OMP_NUM_THREADS=1; echo 1000 > /proc/self/oom_score_adj
rs=$1; n=$2; seed=$3; c=$4
S=/workspace/x_sc54_dense/claude_gpa/research/gas-pair-amplitude/states/theory
while [ $(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo) -lt 2500 ]; do sleep 5; done
CROWD=$c nice -n 19 engine/energy_crowd sc 27 27 $rs 74 74 12 12 7 4 $S/sc54_rs$rs.txt $n $seed > crowd_rs${rs}_n${n}_s${seed}_c${c}.log 2>&1
