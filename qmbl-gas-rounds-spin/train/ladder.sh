#!/bin/bash
# ladder.sh CELL INSTANCE TRAINED_RS RS...: each density starts from the one before
export JAX_PLATFORMS=cpu; cd /home/user/lq; P=/home/user/v/bin/python; T=/home/user/gr/qmbl-gas-rounds/train; N=$1; I=$2; A=$3; shift 3
for R in $@; do
  $P fromq2.py q${N}_$R.npz ${I}_$R.json d${N}_$R.npz --walkers 128 --seconds 90 --teach c${N}_$A.npz q${N}_$A.npz > d${N}_$R.log 2>&1
  $P $T/train.py d${N}_$R.npz c${N}_$R.npz --iters ${ITERS:-15} --nw 1024 --moves 7 --burn 40 --clip 0.2 --most 1.2 --memory 0.88 --share 0.4 --stat c${N}_$A.npz.stat.npz --quiet 1 --settle 0.5 > c${N}_$R.log 2>&1
  A=$R
done
