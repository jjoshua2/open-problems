#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4
python3 -m pip install --quiet numpy
python3 prepare.py
g++ -O3 -march=native -ffp-contract=off -std=c++17 -fPIC -shared -fopenmp spin.cpp -o spin.so
python3 -u compare.py "$SITES"
