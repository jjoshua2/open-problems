#!/bin/bash
# after v17: the last rows with no entry on their cell, one run at a time: 188 electrons at rs 100, 169 electrons all spins alike
. ./lib.sh
while pgrep -f "bash (rq6|v16|v17).sh" >/dev/null; do sleep 20; done
for q in 188:100:141:47 169p:70:169:0 169p:60:169:0 169p:30:169:0 169p:40:169:0 169p:80:169:0; do IFS=: read c d u w <<< $q; for k in 1 2; do m=first; [ $k = 2 ] && m=second; [ -f runs/v_${c}_${d}_s$k.json ] || $PY vscore.py runs/v_${c}_${d}_s$k.json runs/h${c}_$d.npz $u:$w $d $k $m 65536 32 >> runs/v_${c}_${d}_s$k.log 2>&1; done; done
