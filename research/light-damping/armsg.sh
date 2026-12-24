#!/bin/bash
# armsg.sh SEED ITERS lam...: same start, same walkers, same random numbers
S=$1;N=$2;shift 2;PY=/home/claude/w/vv/bin/python
for l in "$@"; do o=arm_s${S}_n${N}_$l
$PY -u vmc.py $o --cfg "$(cat cfg26)" --init g1.npz --useavg 0 --iters $N --seed $S --pool 256 --push 1 --floor .2 --dtau 0.7 --decay 200 --mu 0 --lam $l --lam0 $l --clip .2 --tmax 20000 >> $o.log 2>&1
$PY evalg.py $o.npz 32 >> evals.txt 2>&1
done
