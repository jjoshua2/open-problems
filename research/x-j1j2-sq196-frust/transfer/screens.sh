set -eu
for x in inputs/100-refit_0{6,48,46,44}_pbc.npz inputs/144-two_0.{44,46}_bc1-1.npz inputs/144-new06.npz inputs/196-two_0.{48,44,46}_bc11.npz inputs/196-refit_0.6_bc11.npz inputs/{pyrochlore-*,shuriken_96}.npz
do
 p=$(basename "$x" .npz)
 python run.py "$x" "out/p-$p.npz" 121 .05 --burn 56 --steps 128
done
