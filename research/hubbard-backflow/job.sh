#!/bin/bash
# train, then measure from random starts: job.sh name init steps lr lr_end freeze U t2 [chains per samples burn thin]
o=runs/$1; [ -f $o.done ] && exit
python3 ttrain.py --kind cbf --init $2 --out $o --steps $3 --lr $4 --lr_end $5 --freeze "$6" --U $7 --t2 $8 --chains ${9:-256} --per ${10:-16} --thin 1 --burn 60 --minutes 100 --seed 9 >> $o.out 2>&1
python3 tmeasure.py $o.npz 256 ${11:-400} ${13:-1} ${12:-250} 78 >> runs/measured.txt && touch $o.done
