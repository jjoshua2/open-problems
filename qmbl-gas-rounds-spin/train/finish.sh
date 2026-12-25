#!/bin/bash
# finish.sh STATE.npz INSTANCE: numbers alone, logpsi-check, own sampling, the verifier's evaluate() with the compiled engine
S=$1; I=$2; R=/home/user/open-problems/qmbl-gas-rounds-spin; W=/home/user/fin/$I; mkdir -p $W $R/states/$I; export JAX_PLATFORMS=cpu; cd /home/user/gr/qmbl-gas-rounds/train; J=/home/user/qmbl/data/HEG3D/$I.json
/home/user/v/bin/python final.py $S $W > $W/final.log 2>&1 && cp $W/params.npz $R/states/$I/params.npz
/home/user/vv/bin/python /home/user/ver/op_verify.py logpsi-check --instance-file $J --state jax:/home/user/gr/qmbl-gas-rounds/state.py:build --params $W/params.npz --configs $W/cfg.npz > $W/logpsi.log 2>&1
[ "$3" = quick ] && exit 0
[ -f $W/own1.json ] || /home/user/v/bin/python own.py $S ${OWN:-16384} $W/own1.json --walkers 512 --burn 100 --seed 21 > $W/own1.log 2>&1
[ "$3" = noscore ] && exit 0
VERIFIER=/home/user/ver /home/user/vv/bin/python score.py $J $W/params.npz 5 $W/score1.json ${SCORE:-16384} > $W/score1.log 2>&1
