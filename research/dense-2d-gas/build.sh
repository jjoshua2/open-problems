#!/bin/bash
# needs: python3 -m pip install scipy-openblas64
cd "$(dirname "$0")"; B=$(python3 -c "import scipy_openblas64 as s;print(s.get_lib_dir())")
g++ -std=c++17 -O3 -march=native -ffast-math -mprefer-vector-width=512 -fopenmp -shared -fPIC layer.cpp -o liblayer.tmp.so -L$B -lscipy_openblas64_ -Wl,-rpath,$B -lmvec -lm
mv liblayer.tmp.so liblayer.so
