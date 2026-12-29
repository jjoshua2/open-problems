#!/bin/bash
# cmp.sh CELL RUN1 RUN2 : the shared verifier's compare-evaluators on samples of both runs, result in cmp/CELL.json
cd /home/claude/pm; export PMCODE=/home/claude/pm/qmbl-heg2d-pair-motion JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1; c=$1
[ -f cmp/$c.npz ] || /home/claude/vver/bin/python cmpev.py $c r/$c/$2.json.blocks r/$c/$3.json.blocks cmp/$c.npz 2>&1 | tail -3
case $c in *p*) S=bx/qmbl-heg2d-pair-motion/state.py;; *) S=qmbl-heg2d-pair-motion/state.py;; esac
/home/claude/vres/bin/python /home/claude/ri/verify.py compare-evaluators --instance-file inst$c.json --state jax:$S:build --params r/$c/params.npz --configs cmp/$c.npz --chunk-size 4 --out cmp/$c.json > cmp/$c.log 2>&1; echo "$c exit $?"; python3 -c "
import json;d=json.load(open('cmp/$c.json'));print(d['verifier'],d['n'],d['pass'],{k:v['max_abs'] for k,v in d['checks'].items()})"
