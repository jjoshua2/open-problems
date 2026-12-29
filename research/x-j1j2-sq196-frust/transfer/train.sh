set -eu
python fit.py sq-12x12-0.6 host12.npz init=bcs sup=1x1 sym=1 bc=1,-1 seed=137 steps=150 S=2400 chains=32 log=20
python two.py sq-12x12-0.6 host12.npz inputs/144-new06.npz 112 32
python run.py inputs/144-new06.npz out/p-144-new06.npz 121 .05 --burn 56 --steps 128
