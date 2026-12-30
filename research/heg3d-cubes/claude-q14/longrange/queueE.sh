#!/bin/bash
# states with plane-wave (long-range) backflow; resumable
cd /home/claude/q14c; export OPENBLAS_NUM_THREADS=1 NOSLOPE=1; PY=/home/claude/vver/bin/python; F=up,ua,pc,ps,T,ep,ea,bc,bs
r(){ [ -f runs/$1.done ] || { $PY opt.py runs/$1.npz "${@:2}" >> runs/$1.log 2>&1 && touch runs/$1.done; }; }
c(){ [ -f runs/$1.crowd ] || { $PY crowd.py runs/$1.npz $2 $3 4 $4 > runs/$1.crowd.tmp 2>&1; mv runs/$1.crowd.tmp runs/$1.crowd; }; [ -f runs/$1.drop ] || { $PY drop.py runs/$1.npz $2 $3 4 $4 > runs/$1.drop.tmp 2>&1; mv runs/$1.drop.tmp runs/$1.drop; }; }
v(){ [ -f runs/v_$1.json ] || $PY vscore.py runs/v_$1.json runs/$2.npz "${@:3}" >> runs/v_$1.log 2>&1; }
b(){ v $1_$2_s2 d$1_$2 $1 $2 2 second 65536 $3; v $1_$2_s1 d$1_$2 $1 $2 1 first 65536 $3; }
t(){ r d$1_$2 $1 $2 ../q14/runs/c$1_$2.npz $3 $4 $5 4 $6 $F; c d$1_$2 $1 $2 $6; }
while pgrep -f 'vscore.py runs/v_114_2_s2' >/dev/null; do sleep 3; done
b 114 2 64; b 114 0.5 64; b 114 5 64; b 114 20 64; b 114 10 64; b 162 10 64; b 162 20 64; b 162 1 64; t 246 1 60 400 .1 .06; b 246 1 32; b 162 5 64
