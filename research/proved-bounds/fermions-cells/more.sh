#!/bin/bash
# more.sh NAME JSON : goes on with the search of family.sh, then polishing and proof
set -e
cd "$(dirname "$0")"
[ -f build/$1_a.done ] || MEMORY=12 python3 whole.py $1_b "$2" '[[1.0,200],[0.3,150]]' '[[16,[[0.3,80]]]]' $1_a
python3 refine.py $1_b 48 20
mv certificates/$1_b_g48.npz certificates/$1.npz
python3 floors.py $1
/tmp/hub/rb/fermions-cells/breaker/check.sh $1
