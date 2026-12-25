#!/bin/bash
# Leave one term out: from the trained 6x16 state, each term set to zero and the rest retrained for the same number of steps, then measured. usage: ablate.sh start.npz steps
for v in none fm hop kap star fm,hop,kap; do o=runs/lo_${v//,/_}; [ -f $o.done ] && continue
  python3 drop.py $1 ${o}_0.npz $v; f=$v; [ $v = none ] && f=
  python3 ttrain.py --kind cbf --init ${o}_0.npz --out $o --freeze "$f" --steps $2 --lr 0.2 --per 16 --thin 1 --burn 30 --minutes 60 --seed 7 > $o.out 2>&1
  python3 tmeasure.py $o.npz 256 400 1 300 77 >> runs/lo_measured.txt && touch $o.done
done
