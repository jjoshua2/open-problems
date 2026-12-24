#!/bin/bash
# cell.sh CELL K ITERS NW SEED1 SEED2 : carry the 58-electron state at the same density, train, crowded tests, export, two full runs. Every stage resumes or is skipped.
cd /home/claude/ib/m; export OPENBLAS_NUM_THREADS=4; PY=/home/claude/vver/bin/python; c=$1; n=${c%b*}; rs=${c#*b}; h=$((n/2)); export INST=inst$c.json; mkdir -p sc; T=t$c
echo "{\"nup\":$h,\"ndn\":$h,\"layers\":3,\"K\":$2,\"npw\":6,\"rs\":$rs.0}" > cfg$c
[ -f s$c.npz ] || NDEV=1 $PY resize.py p58_$rs.npz 29 29 $rs $h $h $2 s$c.npz > $T.resize 2>&1
[ -f $T.warm ] || { I=""; [ -f ${T}w.npz ] || I="--init s$c.npz"; $PY vmc.py ${T}w --cfg "$(cat cfg$c)" $I --useavg 0 --nw $4 --iters 6 --burn 160 --nst 10 --floor .2 --tmax 30000 --dtau .7 --decay 20 --mc .8 --mu 0 --lam 2e-2 --lam0 .1 --clip .2 >> ${T}w.log 2>&1 && touch $T.warm; }
[ -f $T.trained ] || { I=""; [ -f ${T}b.npz ] || I="--init ${T}w.npz"; $PY vmc.py ${T}b --cfg "$(cat cfg$c)" $I --useavg 0 --nw $4 --iters $3 --burn 20 --nst 10 --pool 128 --push 1 --floor .2 --tmax 30000 --dtau .7 --decay 14 --mc .9 --mu 0 --lam 2e-2 --lam0 .03 --clip .2 >> ${T}b.log 2>&1 && touch $T.trained; }
[ -f $T.pocket ] || { $PY pocket.py ${T}b.npz > $T.pocket.tmp 2>&1 && mv $T.pocket.tmp $T.pocket; }
[ -f $T.crowd ] || { $PY crowd.py ${T}b.npz 400 > $T.crowd.tmp 2>&1 && mv $T.crowd.tmp $T.crowd; }
[ -f params_$c.npz ] || NDEV=1 $PY export.py ${T}b.npz params_$c.npz > $T.export 2>&1
[ -f sc/${c}_1.json ] || $PY score_fast.py params_$c.npz $5 sc/${c}_1.json > sc/${c}_1.log 2>&1
[ -f sc/${c}_2.json ] || $PY score_fast.py params_$c.npz $6 sc/${c}_2.json second > sc/${c}_2.log 2>&1
