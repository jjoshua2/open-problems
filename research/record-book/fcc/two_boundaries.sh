#!/bin/bash
# The same electrons in the same cube under two boundary conditions, for three kinds of state. Read the output with two_boundaries.py.
# About 70 minutes on 4 cores.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
g++ -O3 -march=native -fopenmp -o heg3d heg3d.cpp && g++ -O3 -march=native -fopenmp -o backflow_twist backflow_twist.cpp || exit 1
# plain state, variational and fixed node: electrons up and down, rs, moves between samples, time step, rounds of two seeds
plain() {
  for round in $(seq 1 "$6"); do for seed in 1 2; do for t in "1 0 0" "1 1 0"; do
    echo "./heg3d sc $1 $2 $3 64 1000 80 1500 $4 $5 $((round * 10 + seed)) $t > out_plain_$1_$2_$3_${t// /}_$((round * 10 + seed)).txt"
  done; done; done
}
# backflow state, variational, 20+20 electrons: rs, range / rs, strength for unlike and like spins, seeds
backflow() {
  for seed in $(seq 1 "$5"); do for t in "1 0 0" "1 1 0"; do
    echo "./backflow_twist run sc 20 20 $1 4500 $((100 * $1 + seed)) $t $2 $3 $4 > out_backflow_20_20_$1_${t// /}_$seed.txt"
  done; done
}
{
  plain 20 20 5 6 0.3 6; plain 20 20 10 24 1.2 10; plain 20 20 30 40 9 6; plain 20 0 30 40 9 6
  backflow 5 1.0 0.22 0.15 12; backflow 10 0.9 0.40 0.33 16
} | xargs -P "$(nproc)" -I{} sh -c '{}'
