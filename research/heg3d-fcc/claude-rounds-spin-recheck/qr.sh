#!/bin/bash
# worker: next unfinished cell of cells.txt with screen.py (unchanged, commit 18f90314); start twice with 2 cores each; resumes from the save, seed kept
cd /home/claude/rr; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${T:-2} OMP_WAIT_POLICY=passive
while true; do did=0; while read c; do [ -f runs/scr_$c.json ] && continue; [ $(cat runs/$c.tries 2>/dev/null | wc -l) -ge 6 ] && continue; exec 9>runs/$c.lock; flock -n 9 || continue; [ -f runs/scr_$c.json ] && continue; date -u >> runs/$c.tries
 /home/claude/vver/bin/python screen.py $c >> runs/scr_$c.log 2>&1 9>&-; did=1; exec 9>&-; break; done < cells.txt; [ $did = 0 ] && exit; done
