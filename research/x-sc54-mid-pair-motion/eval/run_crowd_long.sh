#!/bin/bash
# run_crowd.sh rs [statefile] [tag] : crowded-start check, starts in 1.0, 0.3, 0.15 L, 8 chains each, 3000 moves
D=/workspace/x_sc54_mid/wt/research/x-sc54-mid-pair-motion; O=/workspace/x_sc54_mid/runs
export OMP_NUM_THREADS=1; echo 1000 > /proc/self/oom_score_adj
rs=$1; st=${2:-$D/states/sc54_rs$rs.txt}; tag=${3:-theory}
nice -n 19 $D/gas-pair-amplitude/engine/crowd0315 sc 27 27 $rs 74 74 12 12 7 4 $st 12000 8 > $O/crowdl_${tag}_rs${rs}.log 2>&1
echo DONE crowd $tag $rs $(date)
