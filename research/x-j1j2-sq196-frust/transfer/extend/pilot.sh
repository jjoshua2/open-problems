# Run from transfer. The smaller three pyrochlore hosts already have 4,096 draw pilots in out/p-*.
set -eu
for spec in 'shuriken_216 128' 'pyrochlore-4x4x4_256 96' 'pyrochlore-4x4x4_256-new 96' 'shuriken_384 64'
do
 set -- $spec
 python run.py "extend/$1.npz" "out/train-$1.npz" 153779 .05 --burn 80 --chains 16 --steps "$2" --scale .85 --quadratic .7225
done
