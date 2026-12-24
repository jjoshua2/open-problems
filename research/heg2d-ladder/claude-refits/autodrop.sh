#!/bin/bash
# runs the crowding test on each cell as soon as its final state exists, next to the final runs
cd /home/claude/refit
while true; do for f in /mnt/project-files/heg2d-refits/*/final.npz; do c=$(basename $(dirname $f)); l=/home/claude/runs/drop-$c-final.log; grep -q "^$c " /home/claude/runs/queue.txt || continue; [ -e /mnt/project-files/heg2d-refits/$c/finals.log ] && continue; [ -e $l ] && [ $l -nt $f ] && continue; OMP_NUM_THREADS=1 nice -n 5 python3 drop.py $c $f 8 > $l 2>&1; done; sleep 20; done
