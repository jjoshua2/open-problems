#!/usr/bin/env bash
set -eu
for src in source radial; do
    g++ -std=c++17 -O3 -march=native -fopenmp -fPIC -shared response/$src.cpp -o response/$src.so
done
python response/build.py
python response/fast.py
python response/open_build.py
