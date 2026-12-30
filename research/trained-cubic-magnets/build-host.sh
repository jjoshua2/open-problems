#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
python3 prepare.py --offline
g++ -O3 -march=native -ffp-contract=off -std=c++17 -fPIC -shared -fopenmp -Wl,-Bsymbolic -DTRANSPORT host.cpp -o fast.so
