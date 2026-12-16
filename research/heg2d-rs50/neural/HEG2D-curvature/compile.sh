set -eu
source env.sh
g++ -O3 -march=native -ffast-math -I"$T" -shared -fPIC "$C/kernel.cpp" "$T/radial.cpp" edges.cpp curvature.cpp -o radial.so
