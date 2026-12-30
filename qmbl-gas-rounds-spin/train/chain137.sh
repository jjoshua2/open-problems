#!/bin/bash
# 137 electrons, all spins alike: each density finished before the next. Marks in done137/, start again to resume. Usage: chain137.sh
cd /home/claude/rr; mkdir -p done137; exec 7>chain137.lock; flock -n 7 || exit
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4; P="/home/claude/vver/bin/python -u"; T=/home/claude/rpol/qmbl-gas-rounds-spin/train; H=/home/claude/rr; Q=/home/claude/q15/entries
step() { m=done137/$1; shift; [ -f $m ] && return; echo "$(date -u +%T) $*"; "$@" && touch $m || { echo "$(date -u +%T) FAILED $*"; exit 1; }; }
carry() { (cd $T; $P fromq.py $Q/fcc_137_P_137_0_$1/params.npz $Q/fcc_137_P_137_0_$1/instance.json $H/d137_$1.npz --walkers 256 --seconds 360 --teach $H/c181_$1.npz $Q/fcc_181_P_181_0_$1/params.npz) > d137_$1.log 2>&1; }
train() { (cd $T; $P train.py $H/d137_$1.npz $H/c137_$1.npz --iters 10 --nw 1024 --moves 7 --burn 20 --clip 0.2 --most 1.2 --memory 0.88 --share 0.4 --stat $H/c181_$1.npz.stat.npz --quiet 1 --settle 0.5) > c137_$1.log 2>&1; }
own() { (cd $T; $P own.py $H/c137_$1.npz 8192 $H/own_137_$1.json --walkers 256 --random --burn 200 --seed 5033) > own_137_$1.log 2>&1; }
starts() { (cd $T; timeout 1500 $P starts.py $H/c137_$1.npz 128 5120) > starts_137_$1.log 2>&1; }
fin() { W=$H/fin/137_$1; mkdir -p $W; J=$Q/fcc_137_P_137_0_$1/instance.json; (cd $T; $P final.py $H/c137_$1.npz $W) > $W/final.log 2>&1 && $P /home/claude/ext-verifier/op_verify.py logpsi-check --instance-file $J --state jax:/home/claude/rpol/qmbl-gas-rounds-spin/state.py:build --params $W/params.npz --configs $W/cfg.npz > $W/logpsi.log 2>&1; }
for R in 50 30 40 60 70 80 100; do step carry$R carry $R; step train$R train $R; step fin$R fin $R; step own$R own $R; step starts$R starts $R; done
echo "$(date -u +%T) all done"
