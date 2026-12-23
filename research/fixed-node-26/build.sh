set -eu
cd "$(dirname "$0")"
N="${1:-26}"
U="${2:-$((N / 2))}"  # electrons with spin up
name="engine$N"
[ "$U" = "$((N / 2))" ] || name="engine${N}_$U"
g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -ffast-math -fno-finite-math-only -fopenmp -shared -fPIC -DNE="$N" -DNU="$U" engine.cpp -o "$name.tmp.so"
mv "$name.tmp.so" "$name.so"  # atomic, a running job keeps the old file
