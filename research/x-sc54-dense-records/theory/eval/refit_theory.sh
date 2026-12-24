#!/bin/bash
# refit_theory.sh rs iters samples : short damped refit of Claude's theory state with Claude's engine trainer, full ranges 74 74 12 12 7 4, all groups, damp 0.5
cd /workspace/x_sc54_dense/theory_eval; mkdir -p refit
export OMP_NUM_THREADS=1; echo 1000 > /proc/self/oom_score_adj
rs=$1; it=$2; n=$3
S=/workspace/x_sc54_dense/claude_gpa/research/gas-pair-amplitude/states/theory
nice -n 19 /workspace/x_sc54_dense/claude_gpa/research/gas-pair-amplitude/engine/train sc 27 27 $rs 74 74 12 12 7 4 $S/sc54_rs$rs.txt refit/sc54_rs${rs}_refit.txt $it $n U,Y,S,T,L,3v,3a 0.5 3 > refit/sc54_rs${rs}_refit.log 2>&1
echo TRAINED $rs $(date)
