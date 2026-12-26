#!/bin/bash
set -euo pipefail
source grid/env.sh
mkdir -p work/guide31
nice -n 12 g++ -O3 -std=c++17 -march=native -shared -fPIC -fopenmp guide31/values.cpp -o work/guide31/values.so
research_cpu guide31/crossfit.py G C
research_cpu guide31/crosscheck.py Z
research_cpu guide31/crosscheck.py "$@"
