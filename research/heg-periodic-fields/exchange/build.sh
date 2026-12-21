set -eu
g++ -std=c++17 -O3 -march=native -fno-math-errno -fopenmp -fPIC -shared exchange/angular.cpp -o exchange/angular.so
