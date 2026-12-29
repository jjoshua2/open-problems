set -e
python add_half.py
g++ -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC half.cpp -o half.so
for seed in 15301 15302; do
 python half.py pyrochlore-2x2x4_64.npz half64-$seed.npz $seed .05 --scale .86 --quadratic .7396 --eta .02 --burn 256 --chains 32 --steps 2048
done
