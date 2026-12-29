set -eu
g++ -O3 -fno-math-errno -march=native -mprefer-vector-width=512 -fassociative-math -fno-signed-zeros -fno-trapping-math -fopenmp -shared -fPIC -I../../code host.cpp -o host.so
python pack.py
