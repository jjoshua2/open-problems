#!/bin/bash
# run_theory.sh rs samples seed : Claude's theory state (fork/claude/project-thread-lvyxf2 research/gas-pair-amplitude/states/theory) energy with its C++ engine
cd /workspace/x_sc54_dense/theory_eval
export OMP_NUM_THREADS=1; echo 1000 > /proc/self/oom_score_adj
rs=$1; n=$2; seed=$3
while [ $(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo) -lt 2500 ]; do sleep 5; done
nice -n 19 /workspace/x_sc54_dense/claude_gpa/research/gas-pair-amplitude/engine/energy sc 27 27 $rs 74 74 12 12 7 4 /workspace/x_sc54_dense/claude_gpa/research/gas-pair-amplitude/states/theory/sc54_rs$rs.txt $n $seed > energy_rs${rs}_n${n}_s${seed}.log 2>&1
echo DONE $rs $n $seed $(date)
