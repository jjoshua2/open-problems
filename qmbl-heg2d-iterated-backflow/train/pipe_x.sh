#!/bin/bash
# pipe_x.sh NPZ TAG RS SEED1 SEED2 : crowded tests and two full runs for the extended state (EXT=shells,gap); resumes
cd /home/claude/n09/m; N=$1; T=$2; PY=/home/claude/vver/bin/python; export INST=inst$3.json EXT=4,16
[ -f $T.pocket ] || { NDEV=4 $PY pocket.py $N > $T.pocket.tmp 2>&1 && mv $T.pocket.tmp $T.pocket; }
[ -f $T.crowd ] || { $PY crowd.py $N 400 > $T.crowd.tmp 2>&1 && mv $T.crowd.tmp $T.crowd; }
[ -f params_$T.npz ] || NDEV=1 $PY export.py $N params_$T.npz > $T.export 2>&1
[ -f sc/${T}_1.json ] || $PY score_fast.py params_$T.npz $4 sc/${T}_1.json > sc/${T}_1.log 2>&1
[ -f sc/${T}_2.json ] || $PY score_fast.py params_$T.npz $5 sc/${T}_2.json second > sc/${T}_2.log 2>&1
