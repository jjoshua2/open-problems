#!/bin/bash
while kill -0 $1 2>/dev/null; do sleep 3; done
cd /home/claude/pm/qmbl-heg2d-pair-motion/train; PY=/home/claude/w/vv/bin/python; export VERIFIER=/home/claude/w/verifier INST=/home/claude/pm/inst.json; D=/home/claude/pm/d; mkdir -p $D
C='{"layers":3,"K":10,"npw":6,"rs":5,"nup":13,"ndn":13}'
for s in 1 2; do for l in 2e-2 2e-3 2e-4; do
$PY -u vmc.py $D/a_${l}_$s --cfg "$C" --init /home/claude/pm/c26b5/sr.npz --pair f0,f2,e0,e2 --lifts 102 --useavg 0 --ema .95 --nw 2048 --floor .2 --tmax 1e9 --dtau .5 --decay 1000 --mu 0 --lam $l --lam0 $l --clip .2 --iters 80 --seed $s --mc 1.9 > $D/a_${l}_$s.log 2>&1
done; done
$PY -u direct.py 131072 /home/claude/pm/c26b5/sr.npz /home/claude/pm/c26b5/train.npz@avg $(ls $D/a_*.npz | sed 's/$/@avg/') > $D/direct.txt 2>&1
NW=2048 $PY -u compare.py 12 20 /home/claude/pm/c26b5/sr.npz $D/a_2e-2_1.npz $D/a_2e-3_1.npz $D/a_2e-4_1.npz $D/a_2e-2_2.npz $D/a_2e-3_2.npz $D/a_2e-4_2.npz /home/claude/pm/c26b5/train.npz > $D/compare.txt 2>&1
