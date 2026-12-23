#!/bin/bash
# opt + fresh samples for one closed-shell cell after another, each density started from the same density of a done cell; then the verifier runs
. ./lib.sh
while pgrep -f "q2.sh" >/dev/null; do sleep 5; done
eps(){ $PY -c "e={30:1.95,40:2.6,50:3.2,60:3.8,70:4.3,80:4.8,100:5.8}; print(round(e[$1]*(130/$2)**.25,2))"; }
cell(){ # NAME NU:ND N SOURCE ITER W SW BLOCKS densities...
  local c=$1 u=$2 n=$3 src=$4 it=$5 w=$6 sw=$7 b=$8; shift 8
  for d in "$@"; do e=$(eps $d $n); r f${c}_$d $u $d runs/f${src}_$d.npz $it $w $((d/4)) 4 $e; s f${c}_$d $u $d 101 $sw $b 4 $e; done; }
D="50 30 40 60 70 80 100"
vv(){ local c=$1 u=$2 sd=$3 m=$4 p=$5; shift 5; for d in "$@"; do v ${c}_${d}_s$sd f${c}_$d $u $d $sd $m 65536 $p; done; }
vv 130 65:65 1 first 64 30 40 60 70 80 100
cell 178 89:89 178 130 100 400 256 8 $D
cell 137p 137:0 137 130 160 600 256 10 $D
cell 226 113:113 226 178 90 300 256 6 $D
cell 181p 181:0 181 137p 100 400 256 8 $D
