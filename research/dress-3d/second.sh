#!/bin/bash
# after the forecast is committed: direct run, refit under the frozen factor, energy of the result.  second.sh rs tau
set -e; PY=${PY:-python}; f=data/pair14_$1.npz; o=data/dressed14_$1.npz
$PY dress3.py direct $f 14 $1 $2 31 100
$PY under.py $f $o 14 $1 6 $2 "u p ps fv ft" 32
$PY compare.py $o 14 $1 $2 51 150
