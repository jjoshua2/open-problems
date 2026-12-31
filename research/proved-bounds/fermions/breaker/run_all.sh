#!/bin/bash
# Replays the referee's checks. Works on a copy of the fermions folder in /tmp/brk_c (the programs have this path built in); nothing under test is changed.
# About 45 minutes on one core. The first half (identity, momenta, floors) is the full independent proof of floors.csv.
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
HERE=$(cd "$(dirname "$0")" && pwd); W=/tmp/brk_c
mkdir -p $W && cp -r $HERE/../*.py $HERE/../*.cpp $HERE/../*.csv $HERE/../certificates $W/ && cp $HERE/*.py $HERE/*.cpp $W/ && cd $W
g++ -O2 -o expand2 expand2.cpp && g++ -O2 -march=native -o wick wick.cpp
ALL="U8_n0875 U8_tm02_n0875 U8_n1 box4_U8_n0875 box4_U8_n1 U12_n0875 U12_tm05_n0875 U12_tp025_n0875 U4_n0875 U4_n1 U6_n1 U2_n1"
for n in $ALL; do python3 dump.py $n | tail -1; python3 identity2.py $n; rm -f $n.job $n.out; done    # operator identity, own algebra (7 min)
python3 identity2.py U8_n0875 break                                                                    # one entry changed by 1e-6: must be noticed
python3 identity2.py U8_n0875 > /dev/null; rm -f *.job *.out
python3 momenta.py $ALL                                                                                # positivity at all momenta (6 min)
python3 floors_check.py                                                                                # all rows of floors.csv (1 min)
for c in a break c b d e; do python3 wick_cases.py $c; done                                              # Slater determinants on real cells (6 min)
python3 ed_run1.py; python3 ed_run2.py                                                                 # exact correlated states on real cells (12 min)
[ -d pub/qmbl ] || git clone --depth 1 https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard.git pub/qmbl
python3 conv.py                                                                                        # parameters in the benchmark's instance files
python3 tables.py U8_n0875 3; python3 tables.py box4_U8_n1 2                                                                   # every row of the author's tables (1 min)
python3 small.py small_t 4.0 -0.3; python3 ph.py                                                       # the cases check_small.py did not finish (6 min)
