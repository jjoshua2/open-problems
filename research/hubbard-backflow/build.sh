#!/bin/bash
# Builds the engines, or the ones named, against the OpenBLAS that ships inside NumPy. usage: PY=python3 bash build.sh [hubbf pbf host tbf cbf rbf]
cd "$(dirname "$0")"
LIB=$(${PY:-python3} -c "import numpy,glob,os;print(glob.glob(os.path.join(os.path.dirname(numpy.__file__),'..','numpy.libs','libscipy_openblas64_*.so'))[0])")
for f in ${@:-hubbf pbf host tbf cbf rbf}; do g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -std=c++17 $f.cpp "$LIB" -Wl,-rpath,"$(dirname "$(realpath "$LIB")")" -o lib$f.tmp.so && mv lib$f.tmp.so lib$f.so; done
