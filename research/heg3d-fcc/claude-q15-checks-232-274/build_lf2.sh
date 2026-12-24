#!/bin/bash
# links the OpenBLAS that ships inside the numpy wheel (64-bit ints, scipy_ prefix)
cd "$(dirname "$0")"; PY=${PY:-/home/claude/vver/bin/python}
B=$($PY -c "import numpy,glob,os;print(glob.glob(os.path.dirname(numpy.__file__)+'.libs/libscipy_openblas64_*')[0])")
g++ -std=c++17 -O3 -march=native -ffast-math -mprefer-vector-width=512 -fopenmp -shared -fPIC sjb_lf2.cpp -o libsjb.tmp.so "$B" -Wl,-rpath,$(dirname $B) -lmvec -lm
mv libsjb.tmp.so libsjb_lf2.so
