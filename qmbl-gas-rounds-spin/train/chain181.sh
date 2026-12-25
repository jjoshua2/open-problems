#!/bin/bash
# all densities of 181 electrons (polarized) from the state trained at rs 50; finished steps leave a mark in done/
cd /home/claude/rr; mkdir -p done; exec 9>chain.lock; flock -n 9 || exit
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4; P=/home/claude/vver/bin/python; Q=/home/claude/q15/entries/fcc_181_P_181_0; H=/home/claude/rr
step() { m=done/$1; shift; [ -f $m ] && return; "$@" && touch $m; }
carry() { (cd T; $P fromq.py ${Q}_$1/params.npz ${Q}_$1/instance.json $H/d181_$1.npz --walkers 256 --seconds 150 --teach $H/c181_$2.npz ${Q}_$2/params.npz) > d181_$1.log 2>&1; }
train() { (cd T; $P train.py $H/d181_$1.npz $H/c181_$1.npz --iters 16 --nw 1024 --moves 7 --burn 20 --clip 0.2 --most 1.2 --memory 0.88 --share 0.4 --stat $H/c181_$2.npz.stat.npz --quiet 1 --settle 0.5) > c181_$1.log 2>&1; }
own() { (cd T; $P own.py $H/c181_$1.npz ${2:-8192} $H/own181_$1.json --walkers 512 --burn 100 --seed 21) > own181_$1.log 2>&1; }
while pgrep -f "train.py .*c181_50.npz" > /dev/null; do sleep 5; done
step own50 own 50
A=50; for R in 60 70 80 100; do step carry$R carry $R $A; step train$R train $R $A; step own$R own $R; A=$R; done
A=50; for R in 40 30; do step carry$R carry $R $A; step train$R train $R $A; step own$R own $R; A=$R; done
