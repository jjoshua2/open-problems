set -eu
for seed in 15303 15304;do
 python half.py shuriken_96.npz half96-$seed.npz $seed .05 --scale .93 --quadratic .8649 --eta .02 --burn 256 --chains 32 --steps 2048
done
