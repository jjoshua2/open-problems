#!/bin/bash
# screen optimiser settings at rs 100 from the same start
. ./lib.sh
while [ ! -f runs/g130_50.sdone ]; do sleep 3; done
for t in "a 1e-3 20" "b 1e-4 20" "c 1e-3 60" "d 1e-4 60" "e 1e-5 60"; do set -- $t; LAM=$2 $PY opt.py runs/x100$1.npz 65:65 100 runs/f130_100.npz 60 600 $3 4 5.8 > runs/x100$1.log 2>&1; done
