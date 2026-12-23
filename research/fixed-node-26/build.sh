set -eu
cd "$(dirname "$0")"
g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC engine.cpp -o engine.so
