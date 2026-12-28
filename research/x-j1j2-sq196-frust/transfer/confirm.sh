set -eu
for p in 'pyrochlore-2x2x4_64 .86 .7396' 'shuriken_96 .93 .8649' 'pyrochlore-2x2x6_96 1.02 1.0404' '100-refit_044_pbc .91 .8281'
do
 set -- $p
 for seed in 70219 80341
 do
  python run.py inputs/"$1".npz out/"c-$1-$seed".npz "$seed" .05 --scale "$2" --quadratic "$3" --burn 96 --steps 768
 done
done
