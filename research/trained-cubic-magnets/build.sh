#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4
python3 prepare.py
g++ -O3 -march=native -ffp-contract=off -std=c++17 -fPIC -shared -fopenmp spin.cpp -o spin.so
g++ -O3 -march=native -ffp-contract=off -std=c++17 -fPIC -shared -fopenmp -Wl,-Bsymbolic host.cpp -o host.so
python3 -u freeze.py "$SITES"
python3 -u reference.py "$SITES"
g++ -O3 -march=native -ffp-contract=off -std=c++17 -fPIC -shared -fopenmp -Wl,-Bsymbolic -DTRANSPORT host.cpp -o fast.so
python3 -u speed.py "$SITES"
