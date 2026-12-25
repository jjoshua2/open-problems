#!/bin/bash
# pack.sh CELL INSTANCE_BASE RS: numbers alone, log psi check by the verifier in its own environment
export JAX_PLATFORMS=cpu OMP_NUM_THREADS=2 OMP_WAIT_POLICY=passive; P=/home/claude/vver/bin/python; W=/home/claude/rounds/w; n=$2_$3; D=/home/claude/rounds/out/$n; mkdir -p $D; cd /home/claude/rounds/qmbl-gas-rounds-spin/train
$P final.py $W/f$1_$3.npz $D > $D/final.log 2>&1; cat $D/final.log
$P /home/claude/ext-verifier/op_verify.py logpsi-check --instance /home/claude/qmbl/data/HEG3D/$n.json --state jax:/home/claude/rounds/qmbl-gas-rounds-spin/state.py:build --params $D/params.npz --configs $D/cfg.npz > $D/logpsi.log 2>&1; cat $D/logpsi.log
