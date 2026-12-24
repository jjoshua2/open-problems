#!/bin/bash
# verifier runs, low priority; only for states whose crowded starts all relaxed. Loops over finished states.
. ./lib.sh
declare -A U=([130]=65:65 [137p]=137:0 [178]=89:89 [181p]=181:0 [169p]=169:0 [226]=113:113 [229p]=229:0 [274]=137:137 [136]=85:51 [140]=105:35 [232]=145:87 [184a]=115:69 [188]=141:47 [152]=133:19 [184b]=161:23 [244]=183:61 [216]=189:27)
one(){ local c=$1 d=$2 sd=$3 m=$4; [ -f runs/v_${c}_${d}_s$sd.json ] && return 1; grep -qs "trapped 0 of" runs/c_h${c}_$d.log || return 1; echo "$c $d $sd"; nice -n 15 $PY vscore.py runs/v_${c}_${d}_s$sd.json runs/h${c}_$d.npz ${U[$c]} $d $sd $m 65536 32 >> runs/v_${c}_${d}_s$sd.log 2>&1; return 0; }
scan(){ for d in 70 60 40 30 80 100; do one 130 $d 1 first && return 0; one 130 $d 2 second && return 0; done
 for c in 178 137p 136 226 140 274 232 181p 184a 188 229p 169p 152 184b 244 216; do one $c 50 1 first && return 0; one $c 50 2 second && return 0; done
 for c in 178 137p 136 140 181p 169p 152 184a 188 184b 226 229p 232 244 216 274; do for d in 70 30 40 60 80 100; do one $c $d 1 first && return 0; one $c $d 2 second && return 0; done; done; return 1; }
while pgrep -f vscore.py >/dev/null; do sleep 2; done
while true; do scan || sleep 30; done
