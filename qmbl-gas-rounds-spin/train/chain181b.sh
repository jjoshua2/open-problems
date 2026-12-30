#!/bin/bash
# rounds state, all spins alike, strict engine build (fd7178a1). Finished steps leave a mark in done2/, so it can be started again. Usage: chain2.sh
cd /home/claude/rr; mkdir -p done2; exec 9>chain2.lock; flock -n 9 || exit
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4; P="/home/claude/vver/bin/python -u"; T=/home/claude/rpol/qmbl-gas-rounds-spin/train; Q=/home/claude/q15/entries; H=/home/claude/rr
step() { m=done2/$1; shift; [ -f $m ] && return; echo "$(date -u +%T) $*"; "$@" && touch $m || { echo "$(date -u +%T) FAILED $*"; exit 1; }; }
E() { echo $Q/fcc_$1_P_$1_0_$2; }
carry() { (cd $T; $P fromq.py $(E $1 $2)/params.npz $(E $1 $2)/instance.json $H/d$1_$2.npz --walkers 256 --seconds ${5:-180} --teach $H/c$3_$4.npz $(E $3 $4)/params.npz) > d$1_$2.log 2>&1; }          # N RS fromN fromRS
train() { (cd $T; $P train.py $H/d$1_$2.npz $H/c$1_$2.npz --iters ${5:-16} --nw 1024 --moves 7 --burn 20 --clip 0.2 --most 1.2 --memory 0.88 --share 0.4 --stat $H/c$3_$4.npz.stat.npz --quiet 1 --settle 0.5) > c$1_$2.log 2>&1; }
own() { (cd $T; $P own.py $H/c$1_$2.npz 8192 $H/own2_$1_$2.json --walkers 512 --burn 300 --seed 3011 $3) > own2_$1_$2.log 2>&1; }
starts() { (cd $T; timeout 2400 $P starts.py $H/c$1_$2.npz 128 5120) > starts2_$1_$2.log 2>&1; }
A=50; for R in 60 70 80 100; do step carry181_$R carry 181 $R 181 $A; step train181_$R train 181 $R 181 $A; step own181_$R own 181 $R; A=$R; done
A=50; for R in 40 30; do step carry181_$R carry 181 $R 181 $A; step train181_$R train 181 $R 181 $A; step own181_$R own 181 $R; A=$R; done
step own181_50 own 181 50 "--random --burn 2000"
for R in 30 40 60 70 80 100; do step starts181_$R starts 181 $R; done
echo "$(date -u +%T) all done"
