#!/bin/bash
# run.sh CELL N NUP RS SOURCE UNTIL [extra cell.py options]
cd /home/claude/pm/qmbl-heg2d-pair-motion/train
export OPENBLAS_NUM_THREADS=1 VERIFIER=${VERIFIER:?} VERIFIER_PYTHON=/home/claude/vver/bin/python
c=$1; n=$2; u=$3; rs=$4; src=$5; un=$6; shift 6
exec /home/claude/vver/bin/python -u cell.py $n $u $rs $src /home/claude/pm/r/$c /home/claude/pm/inst$c.json --until $un --law 1 "$@" >> /home/claude/pm/r/$c.log 2>&1
