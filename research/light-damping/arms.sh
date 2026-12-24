#!/bin/bash
# arms.sh SEED STEPS TAG d1 d2 ...: one arm per damping from the same start, one thread each
cd /home/claude/w; s=$1; n=$2; t=$3; shift 3; for d in "$@"; do vv/bin/python -u code/jk.py 10 0.6 jrun/$t${s}_$d --init jrun/base$s/s.npz --steps $n --threads 1 --seed $s --diag $d $EXTRA > jrun/$t${s}_$d.log 2>&1 & done; wait
