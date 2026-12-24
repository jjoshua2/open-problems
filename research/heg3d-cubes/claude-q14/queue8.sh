#!/bin/bash
# 246 e checks (65,536 samples a run), then the refits of the older cubes
cd /home/claude/q14; export OPENBLAS_NUM_THREADS=1 NOSLOPE=1; PY=/home/claude/vver/bin/python
while pgrep -f 'vscore.py runs/v_246_10_s2' >/dev/null; do sleep 5; done
v(){ [ -f runs/v_$1.json ] || $PY vscore.py runs/v_$1.json runs/$2.npz "${@:3}" >> runs/v_$1.log 2>&1; }
h(){ v $1_$2_s2 c$1_$2 $1 $2 2 second 65536 32; v $1_$2_s1 c$1_$2 $1 $2 1 first 65536 32; }
v 246_10_s2 c246_10 246 10 2 second 65536 32; v 246_10_s1 c246_10 246 10 1 first 65536 32
h 246 5; h 246 20; h 246 1
exec ./queue7.sh
