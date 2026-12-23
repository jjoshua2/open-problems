#!/bin/bash
# production: LAM 1e-8, tau 0.5 rs; every density starts from a finished neighbour
. ./lib.sh
export LAM=1e-8
while pgrep -f "q2e.sh" >/dev/null; do sleep 3; done
D="100 80 70 60 50 40 30"
eps(){ $PY -c "e={30:1.95,40:2.6,50:3.2,60:3.8,70:4.3,80:4.8,100:5.8}; print(round(e[$1]*(130/$2)**.25,2))"; }
cell(){ # NAME NU:ND N SOURCE(cell name) ITER W SW BLOCKS densities...
  local c=$1 u=$2 n=$3 src=$4 it=$5 w=$6 sw=$7 b=$8; shift 8
  for d in "$@"; do e=$(eps $d $n); r h${c}_$d $u $d runs/h${src}_$d.npz $it $w $((d*4/10)) 4 $e; s h${c}_$d $u $d 101 $sw $b 4 $e; done; }
s h130_100 65:65 100 101 256 10 4 5.8
r h130_80 65:65 80 runs/h130_100.npz 60 800 32 4 4.8; s h130_80 65:65 80 101 256 10 4 4.8
r h130_70 65:65 70 runs/h130_80.npz 60 800 28 4 4.3;  s h130_70 65:65 70 101 256 10 4 4.3
r h130_60 65:65 60 runs/h130_70.npz 60 800 24 4 3.8;  s h130_60 65:65 60 101 256 10 4 3.8
s h130_50 65:65 50 101 256 10 4 3.2
r h130_40 65:65 40 runs/h130_50.npz 60 800 16 4 2.6;  s h130_40 65:65 40 101 256 10 4 2.6
r h130_30 65:65 30 runs/h130_40.npz 60 800 12 4 1.95; s h130_30 65:65 30 101 256 10 4 1.95
cell 178 89:89 178 130 70 500 256 8 $D
cell 137p 137:0 137 130 90 600 256 10 $D
cell 226 113:113 226 178 60 400 256 6 $D
cell 181p 181:0 181 137p 60 500 256 8 $D
