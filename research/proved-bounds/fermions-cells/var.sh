#!/bin/bash
# var.sh NAME JSON : a search only, to compare sets of operators on the 4 by 4 cell; nothing is kept but NAME.log
cd "$(dirname "$0")"; LOCK=/tmp/$1.lock OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 cell.py $1 "$2" > $1.log 2>&1; rm -f certificates/$1.npz build/$1.npz
