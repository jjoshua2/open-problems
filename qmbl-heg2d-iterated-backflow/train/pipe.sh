#!/bin/bash
# pipe.sh TAG RS SEED1 SEED2 : fine-tune, crowded tests, two full runs; every stage resumes or is skipped if done
cd /home/claude/n09/m; T=$1; PY=/home/claude/vver/bin/python; export INST=inst$2.json
C="{\"layers\":3,\"K\":10,\"npw\":6,\"rs\":$2}"
[ -f $T.trained ] || { [ -f ${T}b.npz ] && I="" || I="--init $T.npz"
 $PY vmc.py ${T}b --cfg "$C" $I --useavg 0 --nw 4096 --iters 32 --burn 20 --pool 256 --push 1 --floor .2 --tmax 20000 --dtau 0.7 --decay 14 --mc 1.08 --mu 0 --lam 2e-2 --lam0 .03 --clip .2 >> ${T}b.log 2>&1 && touch $T.trained; }
[ -f $T.pocket ] || { NDEV=4 $PY pocket.py ${T}b.npz > $T.pocket.tmp 2>&1 && mv $T.pocket.tmp $T.pocket; }
[ -f $T.crowd ] || { $PY crowd.py ${T}b.npz 400 > $T.crowd.tmp 2>&1 && mv $T.crowd.tmp $T.crowd; }
[ -f params_$T.npz ] || NDEV=1 $PY export.py ${T}b.npz params_$T.npz > $T.export 2>&1
mkdir -p sc; [ -f sc/${T}_1.json ] || $PY score_fast.py params_$T.npz $3 sc/${T}_1.json > sc/${T}_1.log 2>&1
[ -f sc/${T}_2.json ] || $PY score_fast.py params_$T.npz $4 sc/${T}_2.json second > sc/${T}_2.log 2>&1
