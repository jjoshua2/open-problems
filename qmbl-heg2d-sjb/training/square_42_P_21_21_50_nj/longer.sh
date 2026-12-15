#!/bin/bash
# ab/longer.sh INSTANCE CORES ITERS : continue SJB stage 2 from its last checkpoint (stage 3, same settings, lower trust),
# average the second half, paired comparison against final/INSTANCE/final_state.npz (3 seeds).
I=$1; C=$2; K=${3:-20}; S=/workspace/hubbard/heg/sjb; D=$S/ab/$I; mkdir -p $D; cd $D
. /workspace/hubbard/venv/bin/activate; export NUMBA_NUM_THREADS=2 HEG_INSTANCE=/workspace/hubbard/heg/inst/HEG2D_$I.json
taskset -c $C python $S/sjb_vmc.py train --init $S/runs/s2_${I}_024.npz --out s3 --iters $K --chains 40 --samples 640 --thin 16 --reg .005 --trust .03 --rate 140 --burn 1500 --burn0 1500 --seed 17 > s3.log 2>&1
H=$((K/2)); taskset -c $C python $S/sjb_vmc.py average --out s3_avg.npz $(for k in $(seq -f %03g $H $((K-1))); do echo s3_$k.npz; done) >> s3.log 2>&1
python - <<'EOF'
import numpy as np
for src, dst in (('/workspace/hubbard/heg/sjb/final/' + __import__('os').environ['HEG_INSTANCE'].split('HEG2D_')[1][:-5] + '/final_state.npz', 'A_sjb.npz'), ('s3_avg.npz', 'B_s3.npz')):
    z = dict(np.load(src)); z.update(w=np.zeros((12, 64)), bb=np.zeros(64), a=np.zeros(64)); np.savez(dst, **z)
EOF
for s in 11 12 13; do taskset -c $C python $S/nj_joint.py paired --a A_sjb.npz --b B_s3.npz --seed $s --out pair_s3_$s >> s3.log 2>&1; done
echo done >> s3.log
