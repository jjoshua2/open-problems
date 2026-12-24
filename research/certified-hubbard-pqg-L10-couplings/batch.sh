#!/bin/bash
set -u
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
ulimit -v 3000000
for U in 4 6 8; do
  date -u
  timeout 225 python -u solve_case.py "$U" > "U${U}_solve.log" 2>&1
  rc=$?
  echo solve_exit=$rc >> "U${U}_solve.log"
  if [ $rc -ne 0 ]; then echo "solver stopped U$U rc$rc"; break; fi
  step=$(python -c "import json; print(json.load(open('U${U}_screen.json'))['best_step'])")
  timeout 150 python -u exact_finite.py 10 "$U" 50 minimal "U${U}_${step}.npz" "U${U}_exact.json" > "U${U}_exact.log" 2>&1
  rc=$?
  echo exact_exit=$rc >> "U${U}_exact.log"
  echo U$U exact_exit=$rc
  cat "U${U}_exact.log"
  if [ $rc -ne 0 ]; then break; fi
done
