#!/bin/bash
# Replays the referee's checks on copies in /tmp/fw_ref (about 50 minutes on one busy core). Nothing under test is changed.
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
B=$(cd "$(dirname "$0")" && pwd); W=/tmp/fw_ref; P=$B/../..
mkdir -p $W/fermions-wide $W/fermions
cp -r $P/fermions-wide/*.py $P/fermions-wide/*.cpp $P/fermions-wide/*.csv $P/fermions-wide/*.npy $P/fermions-wide/certificates $W/fermions-wide/
cp -r $P/fermions/*.py $P/fermions/*.cpp $P/fermions/*.csv $P/fermions/certificates $W/fermions/
g++ -O3 -march=native -o $W/expand $B/expand.cpp; g++ -O3 -march=native -o $W/wick $P/fermions/breaker/wick.cpp
NEW="mid_U4_n0875 mid_U8_n0875 mid_U8_n1 mid_U8_tm02_n0875 mid_U12_tp025_n0875 mid_U12_tm05_n0875 mid_U6_n1 mid_U8_tm03_n0875 mid_U10_n0875"
OLD="U12_n0875 U4_n1 U6_n1 U2_n1 U12_tm05_n0875 U12_tp025_n0875 U4_n0875 U8_tm02_n0875 U8_n0875 U8_n1"
for n in $NEW; do python3 $B/dump.py $W/fermions-wide $n $W/$n.pkl; done
for n in $OLD; do python3 $B/dump.py $W/fermions $n $W/$n.pkl; done                    # for positivity only: their identity was checked by ../../fermions/breaker
python3 $B/identity.py $W $NEW                                                         # exact identity (integers)
python3 $B/positive.py $W $W/fermions-wide/cells.csv $NEW $OLD                         # Z(k) at all momenta of all cells
python3 $B/table.py $W $P/fermions-wide/floors.csv $B/verdict.csv $NEW                 # own floors, verdicts
for c in a b c d; do python3 $B/slater.py $W $c $NEW; done                             # Slater determinants on real cells
python3 $B/correlated.py $W b $NEW                                                     # exact interacting ground state
python3 $B/grid.py $W 50 mid_U8_n0875 mid_U4_n0875 mid_U12_tp025_n0875 mid_U6_n1 mid_U8_tm03_n0875 mid_U10_n0875      # Z(k) between the momenta of the cells
# The two entropy certificates in the lines (4 minutes each): L.npz is the author's L after 14 or 20 steps, made by ../../entropy-fermions/breaker/rerun_check.py
# for n in U12 U12_tm03; do python3 $P/entropy-fermions/breaker/refeval.py $n --from L.npz --iterate 18; done
