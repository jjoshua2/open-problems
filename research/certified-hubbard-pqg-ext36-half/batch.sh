#!/bin/bash
set -u
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for U in 6 4 2; do
 timeout 230 python -u solve_case.py "$U" > "U${U}_solve.log" 2>&1 || { echo "U$U solve failed";exit 1; }
 p=$(python -c "import json; print(json.load(open('U${U}_screen.json'))['best_step'])")
 timeout 140 python -u exact_finite.py 8 "$U" 32 ext36_ph "U${U}_$p.npz" "U${U}_exact.json" > "U${U}_exact.log" 2>&1 || { echo "U$U exact failed";exit 1; }
 echo "U$U exact completed $(tail -2 "U${U}_exact.log")"
done
