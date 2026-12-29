# Post hoc independent kernel check. Do not pool with the two-seed test.
set -eu
python run.py inputs/pyrochlore-2x2x4_64.npz out/direct64.npz 45233 1 --scale .86 --quadratic .7396 --burn 96 --steps 768
python run.py inputs/shuriken_96.npz out/direct96.npz 45233 1 --scale .93 --quadratic .8649 --burn 96 --steps 1536
