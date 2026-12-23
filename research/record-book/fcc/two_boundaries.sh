#!/bin/bash
# The same 20+20 electrons under two boundary conditions, for three kinds of state. Read the output with two_boundaries.py.
# About 45 minutes on 4 cores.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
g++ -O3 -march=native -fopenmp -o heg3d heg3d.cpp && g++ -O3 -march=native -fopenmp -o backflow_twist backflow_twist.cpp || exit 1
# plain state, variational and fixed node: rs, time steps, rounds of two seeds
plain() {
  for round in $(seq 1 "$4"); do for seed in 1 2; do for t in "1 0 0" "1 1 0"; do
    echo "./heg3d sc 20 20 $1 64 1000 80 1500 $2 $3 $((round * 10 + seed)) $t > out_plain_$1_${t// /}_$((round * 10 + seed)).txt"
  done; done; done
}
# backflow state, variational: rs, range / rs, strength for unlike and like spins, seeds
backflow() {
  for seed in $(seq 1 "$5"); do for t in "1 0 0" "1 1 0"; do
    echo "./backflow_twist run sc 20 20 $1 4500 $((100 * $1 + seed)) $t $2 $3 $4 > out_backflow_$1_${t// /}_$seed.txt"
  done; done
}
{ plain 5 6 0.3 6; plain 10 24 1.2 10; backflow 5 1.0 0.22 0.15 12; backflow 10 0.9 0.40 0.33 16; } | xargs -P "$(nproc)" -I{} sh -c '{}'
