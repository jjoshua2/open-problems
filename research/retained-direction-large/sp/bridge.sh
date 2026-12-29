set -e
python add_bridge.py
g++ -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC bridge.cpp -o bridge.so
for seed in 15211 15212; do
 python bridge.py pyrochlore-2x2x4_64.npz bridge64-$seed.npz $seed .05 --scale .86 --quadratic .7396 --eta .02 --burn 256 --chains 32 --steps 2048
done
for seed in 15213 15214; do
 python bridge.py shuriken_96.npz bridge96-$seed.npz $seed .05 --scale .93 --quadratic .8649 --eta .02 --burn 256 --chains 32 --steps 1024
done
