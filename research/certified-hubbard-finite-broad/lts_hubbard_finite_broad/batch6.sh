#!/bin/bash
set -u
for U in 8 6 4 2; do
 p=L6_U${U}_nf18
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 210 python -u finite_solve.py 6 "$U" 18 ext12 1800 "$p" > "$p.solve.log" 2>&1 || { echo "$p solve failed"; continue; }
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 100 python -u exact_finite.py 6 "$U" 18 ext12 "$p.npz" "$p.exact.json" > "$p.exact.log" 2>&1 || { echo "$p exact failed"; continue; }
 echo "$p $(tail -2 "$p.exact.log" | tr '\n' ' ')"
done
