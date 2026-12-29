set -eu
g++ -O3 -fno-math-errno -march=native -mprefer-vector-width=512 -fassociative-math -fno-signed-zeros -fno-trapping-math -fopenmp -shared -fPIC -Isp candidate"$1"/host.cpp -o candidate"$1"/host.so
(cd candidate"$1"; python ../check_frozen.py)
