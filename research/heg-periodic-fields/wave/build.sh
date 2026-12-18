set -eu
g++ -I. -std=c++17 -march=native -fopenmp -fno-math-errno -O3 -shared -fPIC wave/fast.cpp -o wave/value.so
g++ -std=c++17 -march=native -fopenmp -fno-math-errno -O3 -shared -fPIC wave/layer.cpp -o wave/trace.so
