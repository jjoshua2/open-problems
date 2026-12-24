#!/bin/bash
# sequential diagnostic queue for O-07
cd /workspace/o07_orientational_order/research/heg-periodic-fields
export PYTHONPATH=o07:competition:lowq:spinfit:spectra:joint:response:exchange:lattice:origins OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo 1000 > /proc/self/oom_score_adj
B=/workspace/o04_phase_rs30/research/heg-periodic-fields/o04/banks
P=/workspace/hubbard/venv/bin/python
for r in 30 31 32 33; do
  for f in PM stripe; do
    [ -f o07/data/d_$f$r.json ] || nice -n 19 $P o07/run_diag.py race$f$r 64 0 $B o07/data/d_$f$r.json
  done
done
for r in 30 31 32 33; do
  for f in PM stripe; do for j in 0 1; do
    [ -f o07/data/d_L$f${r}_$j.json ] || nice -n 19 $P o07/run_diag.py raceL$f${r}_$j 128 $j $B o07/data/d_L$f${r}_$j.json
  done; done
done
for r in 30 31 32 33; do
  [ -f o07/banks/raceN$r.npy ] && [ ! -f o07/data/d_nematic$r.json ] && nice -n 19 $P o07/run_diag.py raceN$r 64 0 o07/banks o07/data/d_nematic$r.json
done
echo ALLDONE
