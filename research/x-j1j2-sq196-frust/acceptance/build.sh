set -eu
g++ -O3 -fno-math-errno -march=native -mprefer-vector-width=512 -fassociative-math -fno-signed-zeros -fno-trapping-math -fopenmp -shared -fPIC -I "${1:-../code}" mix.cpp -o mix.so
g++ -O3 -fno-math-errno -march=native -mprefer-vector-width=512 -fassociative-math -fno-signed-zeros -fno-trapping-math -fopenmp -shared -fPIC -DREFERENCE -I "${1:-../code}" mix.cpp -o reference.so
