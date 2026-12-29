set -eu
python lattice_two.py pyrochlore-2x2x4_64 lattices/pyro64.npz inputs/pyrochlore-2x2x4_64.npz 160 32
for cell in pyrochlore-2x2x4_64 shuriken_96 pyrochlore-2x2x6_96 pyrochlore-3x3x3_108 pyrochlore-2x4x6_192
do
 python run.py "inputs/$cell.npz" "out/p-$cell.npz" 121 .05 --burn 56 --steps 128
done
