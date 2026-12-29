set -eu
g++ -O3 -fno-math-errno -march=native -mprefer-vector-width=512 -fopenmp -shared -fPIC -I../code extend/first.cpp -o extend/first.so
python extend/rematch.py
