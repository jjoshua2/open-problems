#!/bin/bash
# family.sh name json [first fine grid] : certificate for all cells: coarse grid, a finer one, polishing on 48 by 48 momenta, floors of all shapes
set -e
cd "$(dirname "$0")"
MEMORY=${MEMORY:-12} python3 whole.py $1_a "$2" '[[1.0,80],[1.0,120,1],[1.0,250,1]]' "[[${3:-16},[[0.3,80]]]]" $4
python3 refine.py $1_a 48 20
mv certificates/$1_a_g48.npz certificates/$1.npz
python3 floors.py $1
[ -x /tmp/hub/rb/fermions-cells/breaker/check.sh ] && /tmp/hub/rb/fermions-cells/breaker/check.sh $1
