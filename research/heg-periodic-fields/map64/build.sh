#!/usr/bin/env bash
set -euo pipefail
source flex24/env.sh
mkdir -p work/map64
heg_cpu g++ -O3 -std=c++17 -march=native -shared -fPIC -fopenmp map64/direction.cpp -o work/map64/direction.so
