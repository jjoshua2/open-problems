#!/bin/bash
# all spins alike, N electrons on fcc, taught from 181 electrons: each density finished before the next. Marks in doneN/, start again to resume. Usage: chainpol.sh N RS...
N=$1; shift; cd /home/claude/rr; mkdir -p done${N}; exec 7>chain${N}.lock; flock -n 7 || exit
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4; P="/home/claude/vver/bin/python -u"; T=/home/claude/rpol/qmbl-gas-rounds-spin/train; H=/home/claude/rr; Q=/home/claude/q15/entries
step() { m=done${N}/$1; shift; [ -f $m ] && return; echo "$(date -u +%T) $*"; "$@" && touch $m || { echo "$(date -u +%T) FAILED $*"; exit 1; }; }
carry() { (cd $T; $P fromq.py $Q/fcc_${N}_P_${N}_0_$1/params.npz $Q/fcc_${N}_P_${N}_0_$1/instance.json $H/d${N}_$1.npz --walkers 256 --seconds 360 --teach $H/c181_$1.npz $Q/fcc_181_P_181_0_$1/params.npz) > d${N}_$1.log 2>&1; }
train() { (cd $T; $P train.py $H/d${N}_$1.npz $H/c${N}_$1.npz --iters 10 --nw 1024 --moves 7 --burn 20 --clip 0.2 --most 1.2 --memory 0.88 --share 0.4 --stat $H/c181_$1.npz.stat.npz --quiet 1 --settle 0.5) > c${N}_$1.log 2>&1; }
own() { (cd $T; $P own.py $H/c${N}_$1.npz 8192 $H/own_${N}_$1.json --walkers 256 --random --burn 200 --seed 5033) > own_${N}_$1.log 2>&1; }
starts() { (cd $T; timeout 3000 $P starts.py $H/c${N}_$1.npz 128 5120) > starts_${N}_$1.log 2>&1; }
fin() { W=$H/fin/${N}_$1; mkdir -p $W; J=$Q/fcc_${N}_P_${N}_0_$1/instance.json; (cd $T; $P final.py $H/c${N}_$1.npz $W) > $W/final.log 2>&1 && $P /home/claude/ext-verifier/op_verify.py logpsi-check --instance-file $J --state jax:/home/claude/rpol/qmbl-gas-rounds-spin/state.py:build --params $W/params.npz --configs $W/cfg.npz > $W/logpsi.log 2>&1; }
for R in "$@"; do step carry$R carry $R; step train$R train $R; step fin$R fin $R; step own$R own $R; step starts$R starts $R; done
echo "$(date -u +%T) all done"
