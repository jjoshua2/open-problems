#!/bin/bash
# usage: train.sh rs   Two stages, each step saved: 3 steps in the pair and 3-electron terms, then 3 damped steps with 3r, 3z and M.
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
E=src/research/gas-pair-amplitude/engine; rs=$1; R="30 30 12 12 6 0,4"
in=states/theory_rs$rs.txt
for s in 1 2 3; do
  out=states/rs${rs}_a$s.txt
  [ -s $out ] || $E/train sc 7 0 $rs $R $in $out 1 36000 U,Y,S,T,3v,3a 1 $((10+s)) 100 2 > runs/train_rs${rs}_a$s.log 2>&1
  in=$out
done
for s in 1 2 3; do
  out=states/rs${rs}_b$s.txt
  [ -s $out ] || $E/train sc 7 0 $rs $R $in $out 1 48000 U,Y,S,T,M,3v,3a,3r,3z 0.5 $((20+s)) 100 2 > runs/train_rs${rs}_b$s.log 2>&1
  in=$out
done
echo DONE > runs/train_rs$rs.done
