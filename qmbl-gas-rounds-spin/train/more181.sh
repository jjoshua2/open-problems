#!/bin/bash
# after chain2.sh: numbers alone, the verifier's logpsi-check, and a second measurement from uniform random starts. Usage: more.sh
cd /home/claude/rr; mkdir -p done3; exec 8>more.lock; flock -n 8 || exit
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4; P="/home/claude/vver/bin/python -u"; T=/home/claude/rpol/qmbl-gas-rounds-spin/train; H=/home/claude/rr
until flock -n chain2.lock true; do sleep 10; done
grep -q "all done" chain2.out || { echo "chain2 did not finish"; exit 1; }
step() { m=done3/$1; shift; [ -f $m ] && return; echo "$(date -u +%T) $*"; "$@" && touch $m || echo "$(date -u +%T) FAILED $*"; }
fin() { W=$H/fin/181_$1; mkdir -p $W; J=/home/claude/q15/entries/fcc_181_P_181_0_$1/instance.json
  (cd $T; $P final.py $H/c181_$1.npz $W) > $W/final.log 2>&1 && $P /home/claude/ext-verifier/op_verify.py logpsi-check --instance-file $J --state jax:/home/claude/rpol/qmbl-gas-rounds-spin/state.py:build --params $W/params.npz --configs $W/cfg.npz > $W/logpsi.log 2>&1; }
own() { (cd $T; $P own.py $H/c181_$1.npz 8192 $H/own3_181_$1.json --walkers 512 --random --burn 1000 --seed 4022) > own3_181_$1.log 2>&1; }
for R in 30 40 50 60 70 80 100; do step fin$R fin $R; done
for R in 50 30 100 60 40 80 70; do step own$R own $R; done
echo "$(date -u +%T) all done"
