#!/bin/bash
# verifier runs, low priority; only for states whose crowded starts all relaxed. Loops over finished states.
. ./lib.sh
declare -A U=([130]=65:65 [137p]=137:0 [178]=89:89 [181p]=181:0 [169p]=169:0 [226]=113:113 [229p]=229:0 [274]=137:137)
one(){ local c=$1 d=$2 sd=$3 m=$4; [ -f runs/v_${c}_${d}_s$sd.json ] && return 1; grep -qs "trapped 0 of" runs/c_h${c}_$d.log || return 1; echo "$c $d $sd"; nice -n 15 $PY vscore.py runs/v_${c}_${d}_s$sd.json runs/h${c}_$d.npz ${U[$c]} $d $sd $m 65536 32 >> runs/v_${c}_${d}_s$sd.log 2>&1; return 0; }
scan(){ for w in "1 first" "2 second"; do for c in 130 137p 178 181p 169p 226 229p 274; do for d in 50 70 60 40 30 80 100; do one $c $d $w && return 0; done; done; done; return 1; }
while true; do scan || sleep 30; done
