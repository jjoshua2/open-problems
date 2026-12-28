# Fixed panel. Order balanced across the three seeds.
set -eu
state=runs/two_0.6_bc11.npz
for job in "22 0" "22 .05" "22 1" "33 .05" "33 1" "33 0" "44 1" "44 0" "44 .05"
do
    set -- $job
    python "${DRIVER:-acceptance/run.py}" "$state" "out/panel-$1-$2.npz" "$1" "$2" \
      --steps 96 --burn 80 --scale .8 --quadratic .64
done
