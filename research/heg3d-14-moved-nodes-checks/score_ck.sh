#!/usr/bin/env bash
# score.sh <rs> <params stem> <seed> <cores> [extra op_verify args]
rs=$1; p=$2; seed=$3; cores=$4; shift 4; cd /home/claude/run; export JAX_ENABLE_X64=1; S=qmbl-heg3d-q01-moved-nodes
o=out/score${rs}_$seed; D=/mnt/project-files/heg3d-14-moved-nodes; export HEG_CKPT=/home/claude/run/out/ck${rs}_$seed.pkl
taskset -c $cores ../ver/bin/python ../verifier-ckpt/op_verify.py score --instance-file sc_14_P_7_7_$rs.json --state jax:$S/state.py:build \
 --params $S/states/sc_14_P_7_7_$rs/$p.npz --seed $seed --min-samples 65536 --max-hours 4 --chunk-size 16 --progress $o.prog --out $o.json "$@" > $o.log 2>&1
cp $o.* $D/
