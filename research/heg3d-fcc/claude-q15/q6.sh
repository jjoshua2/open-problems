#!/bin/bash
# larger closed-shell cells; each density starts from the same density of a finished cell. Then crowded starts.
. ./lib.sh
while pgrep -f "q5.sh" >/dev/null; do sleep 3; done
c(){ [ -f runs/c_$1.log ] && grep -q crowded runs/c_$1.log || $PY crowd.py runs/$1.npz $2 $3 4 $4 > runs/c_$1.log 2>&1; }
eps(){ $PY -c "e={30:1.95,40:2.6,50:3.2,60:3.8,70:4.3,80:4.8,100:5.8}; print(round(e[$1]*(130/$2)**.25,2))"; }
cell(){ # NAME NU:ND N SOURCE(cell name) ITER W SW BLOCKS densities...
  local c=$1 u=$2 n=$3 src=$4 it=$5 w=$6 sw=$7 b=$8; shift 8
  for d in "$@"; do e=$(eps $d $n); r h${c}_$d $u $d runs/h${src}_$d.npz $it $w $((d*3/10)) 4 $e; s h${c}_$d $u $d 101 $sw $b 4 $e; c h${c}_$d $u $d $e; done; }
D="100 80 70 60 50 40 30"; E="80 70 60 50 40 30"
cell 137p 137:0 137 130 90 700 256 10 $D
cell 178 89:89 178 130 50 500 256 8 $D
cell 181p 181:0 181 137p 50 500 256 8 $D
cell 169p 169:0 169 137p 50 500 256 8 $E
cell 226 113:113 226 178 50 400 256 6 $D
cell 229p 229:0 229 181p 50 400 256 6 $D
cell 274 137:137 274 226 50 350 256 5 $E
