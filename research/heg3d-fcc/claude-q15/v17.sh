#!/bin/bash
# after v16: full checks at 229 electrons, all spins alike, one run at a time
. ./lib.sh
while pgrep -f "bash (rq6|v16).sh" >/dev/null; do sleep 20; done
for d in 50 70 30 40 60 80 100; do for k in 1 2; do m=first; [ $k = 2 ] && m=second; [ -f runs/v_229p_${d}_s$k.json ] || $PY vscore.py runs/v_229p_${d}_s$k.json runs/h229p_$d.npz 229:0 $d $k $m 65536 32 >> runs/v_229p_${d}_s$k.log 2>&1; done; done
