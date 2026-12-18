set -eu
g++ -std=c++17 -O3 -march=native -fno-math-errno -ffp-contract=fast -fopenmp -shared -fPIC gas.cpp -o gas.so
g++ -std=c++17 -O3 -march=native -fno-math-errno -ffp-contract=fast -fopenmp -shared -fPIC field.cpp -o field.so
g++ -DCOMPACT -std=c++17 -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC field.cpp -o compact.so
g++ -std=c++17 -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC profile.cpp -o profile.so
