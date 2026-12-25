#!/bin/bash
# One 14-electron cell up to the committed forecast: series.sh rs tau   (then: dress3.py direct, under.py, compare.py)
set -e; PY=${PY:-python}; T="u h p ps fv ft orb flow"
[ -f data/parent14_$1.npz ] || $PY parent.py 14 $1 8 $2
$PY full.py data/parent14_$1.npz data/pair14_$1.npz 14 $1 14 $2 "$T"
$PY dress3.py predict data/pair14_$1.npz 14 $1 $2 60 "[0,0.1,0.2]"
