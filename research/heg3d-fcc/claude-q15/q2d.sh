#!/bin/bash
. ./lib.sh
for t in "h 1e-7 60" "i 1e-8 60" "j 1e-6 60"; do set -- $t; LAM=$2 $PY opt.py runs/x100$1.npz 65:65 100 runs/x100f.npz 60 600 $3 4 5.8 > runs/x100$1.log 2>&1; done
