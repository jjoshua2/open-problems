#!/bin/bash
./job.sh T+25 runs/U12.npz 90 2 0.5 "" 12 0.25
./job.sh T-25 runs/U12.npz 90 2 0.5 "" 12 -0.25
./job.sh T-50 runs/T-25.npz 90 2 0.5 "" 12 -0.5
python3 tmeasure.py runs/c48_U12.npz 64 240 2 600 62 >> runs/entries.txt
./job.sh U16 runs/U12.npz 120 2 0.5 "" 16 0
for v in none fm hop kap; do f=$v; [ $v = none ] && f=; ./job.sh l2_$v runs/lo_$v.npz 100 2 0.5 "$f" 8 0; done
