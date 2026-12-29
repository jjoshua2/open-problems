set -e
for args in '64 pyrochlore-2x2x4_64 .86 .7396' '96 shuriken_96 .93 .8649'; do
 set -- $args
 for seed in 14901 14902 14903;do
 python draw.py "$2".npz "$1"-"$seed".npz "$seed" .05 --scale "$3" --quadratic "$4" --chains 32 --steps 512 --burn 128
 done
done
