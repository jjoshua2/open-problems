set -eu
for seed in 395041 681037
do
  date -u
  python run.py inputs/196-two_0.6_bc11.npz "out/valid-$seed.npz" "$seed" .05 --chains 64 --burn 128 --steps 1024
done
date -u
