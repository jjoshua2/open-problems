#!/bin/bash
# bash alt.sh CELL START ROUNDS STEPS EM : a second fitting path from another state, with a higher floor on the effective sample size
export OMP_NUM_THREADS=4 CTANH=0.5; cd /home/claude/refit; c=$1; K=/mnt/project-files/heg2d-refits/$c/alt; W=/home/claude/runs/$c-alt; mkdir -p $K $W; cp -n $2 $K/a0.npz
for r in $(seq $3); do [ -e $K/a$r.npz ] && continue; BF=0 python3 sample.py $W/s$r $c $K/a$((r-1)).npz $((880000+r)) 64 $4 .1 12 > $K/s$r.log 2>&1; python3 fit5.py $c $W/n$r.npz $K/a$((r-1)).npz $5 $W/s$r > $K/fit$r.log 2>&1; cp $W/n$r.npz $K/a$r.npz; done
