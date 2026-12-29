set -eu
python freeze.py "$1"
g++ -O3 -fno-math-errno -march=native -mprefer-vector-width=512 -fassociative-math -fno-signed-zeros -fno-trapping-math -fopenmp -shared -fPIC -Isp candidate"$1"/host.cpp -o candidate"$1"/host.so
python parity.py "$1"
