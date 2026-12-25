#!/bin/bash
# The 6x16 state followed along U: the U = 8 tables measured at each U, then trained there, each run starting from the one before. usage: couple.sh steps "12 16 6"
p=runs/lo_none.npz
for U in $2; do o=runs/U$U; [ $U = 6 ] && p=runs/lo_none.npz
  [ -f $o.done ] || { python3 ttrain.py --kind cbf --init $p --out $o --U $U --t2 0 --steps $1 --lr 0.4 --per 16 --thin 1 --burn 100 --minutes 60 --seed 9 > $o.out 2>&1; python3 tmeasure.py $o.npz 256 400 1 300 78 >> runs/U_measured.txt && touch $o.done; }
  p=$o.npz; done
