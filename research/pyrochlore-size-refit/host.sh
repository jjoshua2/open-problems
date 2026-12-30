set -eu
g++ -O3 -fno-math-errno -march=native -mprefer-vector-width=512 -fopenmp -shared -fPIC host.cpp -o host.so
