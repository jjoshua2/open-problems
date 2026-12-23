#!/bin/bash
tail --pid=4984 -f /dev/null
for t in -0.2 0.1 0.2 -0.1 0.15 0.05; do python3 tmeasure.py runs/m48_$t.npz 64 200 2 500 64 >> runs/entries.txt; done
for v in none fm hop kap; do f=$v; [ $v = none ] && f=; ./job.sh l2_$v runs/lo_$v.npz 100 2 0.5 "$f" 8 0; done
./job.sh U16 runs/U12.npz 120 2 0.5 "" 16 0
