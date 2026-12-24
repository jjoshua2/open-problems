#!/bin/bash
set -eu
L="$1";U="$2";nf=$((L*L/2));p=L${L}_U${U}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
timeout 240 python -u solve_small.py "$L" "$U" > "${p}_solve.log" 2>&1
step=$(python -c "import json;print(json.load(open('${p}_screen.json'))['best_step'])")
timeout 100 python -u exact_finite.py "$L" "$U" "$nf" ext36_ph "${p}_${step}.npz" "${p}_exact.json" > "${p}_exact.log" 2>&1
cat "${p}_screen.json" "${p}_exact.json"
