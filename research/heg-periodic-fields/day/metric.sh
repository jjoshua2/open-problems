#!/bin/bash
set -euo pipefail
source day/env.sh
g++ -std=c++17 -O3 -march=native -fopenmp -shared -fPIC day/gram.cpp -lopenblas -o work/day/gram.so
research_cpu day/gram.py
