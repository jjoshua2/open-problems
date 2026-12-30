#!/bin/bash
# crowded starts, numbers alone with the verifier's logpsi-check, and a second measurement from uniform random starts, all densities. Finished steps leave a mark in done4/. Usage: chain3.sh
cd /home/claude/rr; mkdir -p done4; exec 7>chain3.lock; flock -n 7 || exit
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4; P="/home/claude/vver/bin/python -u"; T=/home/claude/rpol/qmbl-gas-rounds-spin/train; H=/home/claude/rr
step() { m=done4/$1; shift; [ -f $m ] && return; echo "$(date -u +%T) $*"; "$@" && touch $m || echo "$(date -u +%T) FAILED $*"; }
fin() { W=$H/fin/181_$1; J=/home/claude/q15/entries/fcc_181_P_181_0_$1/instance.json
  $P /home/claude/ext-verifier/op_verify.py logpsi-check --instance-file $J --state jax:/home/claude/rpol/qmbl-gas-rounds-spin/state.py:build --params $W/params.npz --configs $W/cfg.npz > $W/logpsi.log 2>&1; }
starts() { (cd $T; timeout 3600 $P starts.py $H/c181_$1.npz 128 5120) > starts2_181_$1.log 2>&1; }
own() { (cd $T; $P own.py $H/c181_$1.npz 8192 $H/own3_181_$1.json --walkers 256 --random --burn 200 --seed 4022) > own3_181_$1.log 2>&1; }
for R in 30 40 50 60 70 80 100; do step fin$R fin $R; done
while pgrep -f "[s]tarts.py" > /dev/null; do sleep 3; done
for R in 50 30 100 60 40 80 70; do step own$R own $R; [ $R = 50 ] || step starts$R starts $R; done
echo "$(date -u +%T) all done"
