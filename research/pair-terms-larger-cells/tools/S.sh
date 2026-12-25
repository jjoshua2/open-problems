source /home/user/pw/lib.sh
s(){ while [ ! -f $W/c/$1_$2$3/export.done ]; do sleep 5; done; python cell.py $1 $(($1/2)) $2 none $W/c/$1_$2$3 $W/i$1_$2.json --law 1 --seeds 101 >> $W/c/$1_$2$3/cell_score.log 2>&1; }
s 58 30 L
s 58 50
s 74 30
s 74 50
s 90 30
