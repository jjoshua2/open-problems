set -eu
g++ -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -shared -fPIC unified/trace.cpp -o unified/power.so
bash wave/build.sh
g++ -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -shared -fPIC unified/bands.cpp -o unified/libbands.so
