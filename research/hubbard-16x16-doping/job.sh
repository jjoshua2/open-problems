#!/bin/bash
# One filling on 16x16, from a 12x12 state: job.sh name start12 trained12 nel steps  (steps of training on 16x16, 0 for none). Writes out/name_*.npz and logs.
set -e; n=$1; S=$2; T=$3; N=$((2 * $4)); K=$5; mkdir -p out; o=out/$n
python3 ns_start.py $S ${o}_s.npz 16 16 $N 2 8 0.05:0.1 128 2 | tee $o.log
python3 pcarry.py $S $T ${o}_s.npz ${o}_c.npz | tail -4 | tee -a $o.log
if [ $K -gt 0 ]; then python3 pairtrain.py --init ${o}_c.npz --out ${o}_t --per 16 --chains 256 --steps $K --lr 3 --minutes ${MIN:-150} | tee -a $o.log; else cp ${o}_c.npz ${o}_t.npz; fi
python3 pfeat.py ${o}_t.npz ${o}_f.npz ${NS:-24} 128 60 22 | tail -2 | tee -a $o.log
python3 pfitsave.py ${o}_t.npz ${o}_r1.npz 0.3 ${o}_f.npz | tee -a $o.log
python3 pfeat2.py ${o}_r1.npz ${o}_v.npz ${NS:-24} 128 20 31 | tail -2 | tee -a $o.log
python3 prefit.py ${o}_r1.npz ${o}_v.npz | tee -a $o.log
