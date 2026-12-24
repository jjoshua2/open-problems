#!/bin/bash
# run_energy.sh rs samples seed [statefile] [tag] : engine energy of a state, ranges 74 74 12 12 7 4
D=/workspace/x_sc54_mid/wt/research/x-sc54-mid-pair-motion; O=/workspace/x_sc54_mid/runs
export OMP_NUM_THREADS=1; echo 1000 > /proc/self/oom_score_adj
rs=$1; n=$2; seed=$3; st=${4:-$D/states/sc54_rs$rs.txt}; tag=${5:-theory}
while [ $(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo) -lt 2500 ]; do sleep 5; done
nice -n 19 $D/gas-pair-amplitude/engine/energy sc 27 27 $rs 74 74 12 12 7 4 $st $n $seed > $O/energy_${tag}_rs${rs}_n${n}_s${seed}.log 2>&1
echo DONE $tag $rs $n $seed $(date)
