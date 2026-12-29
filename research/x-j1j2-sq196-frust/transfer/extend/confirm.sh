set -eu
for spec in 'shuriken_216 .95 .95 768' 'pyrochlore-2x2x6_96 .90 .81 256' 'pyrochlore-3x3x3_108 .72 .5184 256' 'pyrochlore-2x4x6_192 .80 .64 256' 'pyrochlore-4x4x4_256 .85 .7225 192' 'pyrochlore-4x4x4_256-new .85 .7225 192' 'shuriken_384 .85 .7225 128'
do
 set -- $spec
 for seed in 116891 199933
 do
  python run.py "extend/$1.npz" "out/hold-$1-$seed.npz" "$seed" .05 --scale "$2" --quadratic "$3" --burn 128 --chains 16 --steps "$4"
 done
done
