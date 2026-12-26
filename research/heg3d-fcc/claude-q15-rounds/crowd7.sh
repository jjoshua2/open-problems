#!/bin/bash
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive; while pgrep -f crowd6.sh >/dev/null; do sleep 5; done; cd /home/claude/rounds/qmbl-gas-rounds-spin/train
for c in 178 140 232 188 226 274 130; do o=/home/claude/rounds/w/cw${c}_30.log; grep -q "seen -" /home/claude/rounds/w/cr${c}_30.log || grep -qs "^done" $o || { /home/claude/vver/bin/python starts_w.py /home/claude/rounds/w/f${c}_30.npz 72 1800 > $o 2>&1; echo done >> $o; }; done
