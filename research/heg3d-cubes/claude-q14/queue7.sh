#!/bin/bash
# refits of our older cube entries with the capped state, after queue6 (246 e checks)
cd /home/claude/q14; export OPENBLAS_NUM_THREADS=1 NOSLOPE=1; PY=/home/claude/vver/bin/python
while pgrep -f queue6.sh >/dev/null; do sleep 20; done
r(){ [ -f runs/$1.done ] || { $PY opt.py runs/$1.npz "${@:2}" >> runs/$1.log 2>&1 && touch runs/$1.done; }; }
k(){ [ -f runs/$1.crowd ] || { $PY crowd.py runs/$1.npz $2 $3 4 $4 > runs/$1.crowd.tmp 2>&1; mv runs/$1.crowd.tmp runs/$1.crowd; }; }
d(){ [ -f runs/$1.drop ] || { $PY drop.py runs/$1.npz $2 $3 4 $4 > runs/$1.drop.tmp 2>&1; mv runs/$1.drop.tmp runs/$1.drop; }; }
v(){ [ -f runs/v_$1.json ] || $PY vscore.py runs/v_$1.json runs/$2.npz "${@:3}" >> runs/v_$1.log 2>&1; }
b(){ v $1_$2_s2 c$1_$2 $1 $2 2 second 65536 $3; v $1_$2_s1 c$1_$2 $1 $2 1 first 65536 $3; }
t(){ r c$1_$2 $1 $2 $3 $4 $5 $6 4 $7; k c$1_$2 $1 $2 $7; d c$1_$2 $1 $2 $7; }
t 162 10 runs/c162_5.npz 120 500 2 .6
t 162 20 runs/c162_10.npz 120 500 5 1.2
t 114 20 runs/c114_10.npz 120 600 5 1.4
t 114 2  runs/c114_1.npz 120 600 .3 .14
t 114 0.5 runs/c114_1.npz 120 600 .05 .035
t 66 10 runs/c114_10.npz 140 800 2 .8
t 66 20 runs/c66_10.npz 140 800 5 1.6
t 66 5  runs/c114_5.npz 140 800 1 .4
t 66 2  runs/c114_2.npz 140 800 .3 .16
t 66 1  runs/c114_1.npz 140 800 .1 .08
b 162 10 64; b 114 20 64; b 114 2 64; b 66 10 256; b 66 5 256; b 162 20 64; b 66 20 256; b 66 2 256; b 66 1 256; b 114 0.5 64
