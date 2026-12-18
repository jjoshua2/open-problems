set -eu
g++ -std=c++17 -O3 -march=native -fno-math-errno -ffp-contract=fast -fopenmp -shared -fPIC gas.cpp -o gas.so
g++ -std=c++17 -O3 -march=native -fno-math-errno -ffp-contract=fast -fopenmp -shared -fPIC field.cpp -o field.so
