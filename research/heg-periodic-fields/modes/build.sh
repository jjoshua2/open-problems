set -eu
python nodes/assemble.py
python modes/prepare.py
for key in "$@"; do
  g++ -I. -march=native -O3 -std=c++17 -fopenmp -fno-math-errno -fPIC -shared modes/$key.cpp -o modes/$key.so
done
