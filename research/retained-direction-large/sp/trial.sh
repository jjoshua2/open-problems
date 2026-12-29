set -e
python add_trial.py
g++ -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC trial.cpp -o trial.so
for seed in 15011 15012; do
 python trial.py pyrochlore-2x2x4_64.npz direct64-$seed.npz $seed .05 --scale .86 --quadratic .7396 --burn 192 --chains 32 --steps 1536
done
for seed in 15013 15014; do
 python trial.py shuriken_96.npz direct96-$seed.npz $seed .05 --scale .93 --quadratic .8649 --burn 192 --chains 32 --steps 768
done
