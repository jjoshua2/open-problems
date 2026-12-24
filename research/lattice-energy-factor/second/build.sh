#!/bin/sh
cd "$(dirname "$0")" && g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -o libpair.so pair.cpp
g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -o libfast.so fast.cpp
