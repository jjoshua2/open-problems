#!/bin/bash
# check.sh NAME... : the operator identity of stored certificates; prints the constant next to the author's value
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for n in "$@"; do
  python3 dump.py $n > work/$n.out && ./work/torus work/$n.bin >> work/$n.out; rm -f work/$n.bin work/$n.pkl
  echo "$n $(grep -o 'value -[0-9.]*' work/$n.out) | $(grep '^constant' work/$n.out)" | tee -a checked.txt
done
