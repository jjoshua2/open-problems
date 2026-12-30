#!/bin/bash
# states with plane-wave (long-range) backflow; resumable
cd /home/claude/q14c; export OPENBLAS_NUM_THREADS=1 NOSLOPE=1; PY=/home/claude/vver/bin/python; F=up,ua,pc,ps,T,ep,ea,bc,bs
r(){ [ -f runs/$1.done ] || { $PY opt.py runs/$1.npz "${@:2}" >> runs/$1.log 2>&1 && touch runs/$1.done; }; }
c(){ [ -f runs/$1.crowd ] || { $PY crowd.py runs/$1.npz $2 $3 4 $4 > runs/$1.crowd.tmp 2>&1; mv runs/$1.crowd.tmp runs/$1.crowd; }; [ -f runs/$1.drop ] || { $PY drop.py runs/$1.npz $2 $3 4 $4 > runs/$1.drop.tmp 2>&1; mv runs/$1.drop.tmp runs/$1.drop; }; }
v(){ [ -f runs/v_$1.json ] || $PY vscore.py runs/v_$1.json runs/$2.npz "${@:3}" >> runs/v_$1.log 2>&1; }
b(){ v $1_$2_s2 d$1_$2 $1 $2 2 second 65536 $3; v $1_$2_s1 d$1_$2 $1 $2 1 first 65536 $3; }
t(){ r d$1_$2 $1 $2 ../q14/runs/c$1_$2.npz $3 $4 $5 4 $6 $F; c d$1_$2 $1 $2 $6; }
t 66 1 120 800 .1 .08; t 66 2 100 800 .3 .16; t 66 5 100 800 1 .4; t 114 1 100 600 .1 .07; t 114 2 100 600 .3 .14; t 114 5 100 600 1 .35; t 114 0.5 100 600 .05 .035
t 66 10 80 800 2 .8; t 114 10 60 600 2 .7; t 66 20 80 800 5 1.6; t 114 20 60 600 5 1.4; t 162 1 80 500 .1 .066; t 162 5 80 500 1 .33; t 162 10 60 500 2 .6; t 162 20 60 500 5 1.2
b 66 1 256; b 66 2 256; b 66 5 256; b 66 10 256; b 66 20 256; b 114 1 64; b 114 2 64; b 114 5 64; b 114 0.5 64; b 114 10 64; b 114 20 64
t 246 1 60 400 .1 .06; b 162 1 64; b 162 5 64; b 162 10 64; b 162 20 64; b 246 1 32
