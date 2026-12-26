#!/bin/bash
# full checks of the cells where only the plain state works, one run at a time
. ./lib.sh
declare -A U=([152]=133:19 [184b]=161:23 [244]=183:61 [216]=189:27 [188]=141:47)
for d in 50 30 70 40 60 80; do for c in 152 216 184b 244; do for k in 1 2; do m=first; [ $k = 2 ] && m=second; [ -f runs/v_${c}_${d}_s$k.json ] || $PY vscore.py runs/v_${c}_${d}_s$k.json runs/h${c}_$d.npz ${U[$c]} $d $k $m 65536 32 >> runs/v_${c}_${d}_s$k.log 2>&1; done; done; done
