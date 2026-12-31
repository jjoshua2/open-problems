#!/bin/bash
# all checks on a copy in work/ (about 30 minutes on one core, 2 GB of memory)
set -e
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p work/build; cp ../{relax,cellproof,proof,floors,cells,replay,shapes,certify,solve}.py ../words.cpp ../middle.npy ../cells.csv work/; cp -r ../floors work/
g++ -O3 -march=native -o work/torus torus.cpp
all="P4x4_7_8 P4x8_14_8 P6x6_18_8 n7_U8 n7_U8_tm02"
for n in $all; do python3 dump.py $n; ./work/torus work/$n.bin | tee /dev/stderr | awk '/^constant/{print $2}' > work/$n.const; done
python3 positive_cells.py $all
python3 eigen.py P4x4_7_8 4 4 0 13 1; python3 eigen.py P6x6_18_8 6 6 0 35 1 3; python3 eigen.py n7_U8 7 8 1 1 1 2; python3 eigen.py n7_U8_tm02 7 7 0 2 1 1
python3 eigen.py P4x4_7_8 4 4 0 12 0      # wrong number of electrons: must NOT agree
python3 table.py; python3 forge.py; python3 forge2.py
