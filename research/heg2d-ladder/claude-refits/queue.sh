#!/bin/bash
# runs the cells in /home/claude/runs/queue.txt one after another; edit the file at any time
export OMP_NUM_THREADS=4 CTANH=0.5;   # limit on the three-electron exponent of each electron
 cd /home/claude/refit
while true; do L=$(grep -v '^#' /home/claude/runs/queue.txt | while read c rest; do [ -e /mnt/project-files/heg2d-refits/$c/finals.log ] || [ -e /home/claude/runs/$c.fail ] || { echo "$c $rest"; break; }; done); [ -z "$L" ] && { sleep 10; continue; }
 set -- $L; python3 pipe.py "$@" >> /home/claude/runs/$1.out 2>&1 || touch /home/claude/runs/$1.fail; done
