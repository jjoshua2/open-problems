gcc -O3 -march=native -DBOND=${1:-20} -fopenmp -shared -fPIC state.c -o ${2:-new.so} -lm
