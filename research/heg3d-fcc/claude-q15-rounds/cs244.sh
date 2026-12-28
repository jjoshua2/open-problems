#!/bin/bash
# crowded starts of the five other 244-electron densities, one at a time; a finished one is skipped
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive; W=/home/claude/rounds/w; cd /home/claude/rounds/qmbl-gas-rounds-spin/train
exec 9>$W/cs244.lock; flock -n 9 || exit 0
for d in 40 50 60 70 80; do o=$W/cw244_$d.log; grep -qs '^after' $o && continue; date -u > $W/cw244_$d.t0; /home/claude/vver/bin/python starts_w.py $W/f244_$d.npz 72 5120 > $o 2>&1; date -u >> $W/cw244_$d.t0; done
