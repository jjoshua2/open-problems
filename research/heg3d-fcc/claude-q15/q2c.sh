#!/bin/bash
. ./lib.sh
while pgrep -f q2b.sh >/dev/null; do sleep 2; done
for t in "f 1e-6 60" "g 1e-5 120"; do set -- $t; LAM=$2 $PY opt.py runs/x100$1.npz 65:65 100 runs/x100e.npz 60 600 $3 4 5.8 > runs/x100$1.log 2>&1; done
