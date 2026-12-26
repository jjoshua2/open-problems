#!/bin/bash
set -eu
cd "$(dirname "$0")"
blas=$(python3 -c "import numpy,glob,os;print(glob.glob(os.path.dirname(numpy.__file__)+'/../numpy.libs/libscipy_openblas64_*.so')[0])")
g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -fopenmp -shared -fPIC bridge.cpp "$blas" -Wl,-rpath,"$(dirname "$blas")" -o bridge-new.so && mv bridge-new.so bridge.so
