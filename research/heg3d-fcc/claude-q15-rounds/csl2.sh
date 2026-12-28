#!/bin/bash
# after cs244.sh: the slowest clusters with four times more moves, one density at a time
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=4 OMP_WAIT_POLICY=passive; W=/home/claude/rounds/w; while pgrep -f "python starts_long.py" >/dev/null; do sleep 3; done; cd /home/claude/rounds/qmbl-gas-rounds-spin/train
for d in 40 30; do o=$W/cl244_$d.log; grep -qs '^after' $o && continue; /home/claude/vver/bin/python starts_long.py $W/f244_$d.npz 32 20480 > $o 2>&1; done
