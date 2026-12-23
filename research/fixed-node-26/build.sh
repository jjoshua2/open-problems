set -eu
cd "$(dirname "$0")"
g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -DNE="${1:-26}" engine.cpp -o "engine${1:-26}.tmp.so"
mv "engine${1:-26}.tmp.so" "engine${1:-26}.so"  # atomic, a running job keeps the old file
