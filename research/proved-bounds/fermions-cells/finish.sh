#!/bin/bash
# finish.sh NAME : polishing and proof after whole.py
set -e
cd "$(dirname "$0")"
[ -f certificates/$1_a_g48.npz ] || python3 refine.py $1_a 48 20
mv certificates/$1_a_g48.npz certificates/$1.npz
python3 floors.py $1
/tmp/hub/rb/fermions-cells/breaker/check.sh $1
