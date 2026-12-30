#!/bin/sh
cd "$(dirname "$0")" && sh ../build.sh && sh sum2/build.sh && g++ -O3 -march=native -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -DPAIR_CPP="\"$PWD/../pair.cpp\"" -o libmixed.so mixed.cpp
