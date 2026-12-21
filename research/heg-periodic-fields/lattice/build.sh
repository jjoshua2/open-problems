set -eu
for src in anharmonic fermion; do
 g++ -std=c++17 -O3 -march=native -fno-math-errno -fopenmp -fPIC -shared lattice/$src.cpp -o lattice/$src.so
done
