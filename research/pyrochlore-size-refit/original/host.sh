set -eu
g++ -O3 -fno-math-errno -march=native -fopenmp -shared -fPIC host.cpp -o host.so
