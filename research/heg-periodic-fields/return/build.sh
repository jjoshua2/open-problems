set -eu
python return/adapt.py
g++ -I. -O3 -march=native -ffp-contract=fast -fno-math-errno -fopenmp -shared -fPIC -std=c++17 return/large.cpp -o return/large.so
g++ -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC -std=c++17 return/modes.cpp -o return/modes.so
