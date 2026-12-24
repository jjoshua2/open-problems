#!/bin/bash
# extended state at rs 5, 10, 20: training, tests, two full runs; resumes; run one copy only
cd /home/claude/n09/m; PY=/home/claude/vver/bin/python; export EXT=4,16
while pgrep -f "newt.py r5e" > /dev/null; do sleep 5; done
for J in "5 /home/claude/n09/w/final.npz 4 271931 804417" "10 r10b.npz 12 352207 619043" "20 r20b.npz 37 447811 930557"; do set -- $J
 [ -f r$1x.done ] || { $PY newt.py r$1e --init $2 --iters 40 --gam .97 --gmax .97 --dt $3 --lam .1 --floor .1 >> r$1e.log 2>&1 && touch r$1x.done; }
 bash pipe_x.sh r$1e.npz x$1 $1 $4 $5
done
