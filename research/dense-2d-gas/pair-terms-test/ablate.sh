#!/bin/bash
# the same training (300 steps, cell.py's settings) from the same trained state, with or without pair terms, then the two full runs
cd /home/user/pmrun2; export VERIFIER=/home/user/verifier VERIFIER_PYTHON=/home/user/vv/bin/python
while read n up rs vs; do for v in ${vs//,/ }; do r=x${n}_${rs}_$v; mkdir -p $r
NDEV=1 ../venv/bin/python ../entry/ablate.py a${n}_$rs/train.npz $r/source.npz $v > $r/strip.log 2>&1
P=f0,f2,e0,e2; [ $v = none ] && P=none
../venv/bin/python train/cell.py $n $up $rs $r/source.npz $r ../inst/${n}b$rs.json --iters 300 --pair $P --until score > $r.out 2>&1; done; done
