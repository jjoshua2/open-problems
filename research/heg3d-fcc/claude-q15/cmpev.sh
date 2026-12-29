#!/bin/bash
# cmpev.sh CELL NU:ND RS
cd /home/claude/q15; export JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1; PY=/home/claude/vver/bin/python; e=$(ls -d entries/fcc_*_P_${2/:/_}_$3); $PY cmpev.py $1 $2 $3 > cmp/$1_$3.log 2>&1 && $PY /home/claude/index/verify.py compare-evaluators --instance-file $e/instance.json --state jax:$e/state.py:build --params $e/params.npz --configs cmp/$1_$3.npz --chunk-size 4 --out cmp/$1_$3.json >> cmp/$1_$3.log 2>&1; echo "$1 $3 exit $?"
