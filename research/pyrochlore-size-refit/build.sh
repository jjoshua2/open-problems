set -eu
g++ -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC action.cpp -o action.so
