#!/bin/bash
# ab/best.sh INSTANCE CORES : combine the longer-trained SJB base (ab/I/s3_avg.npz) with the neural Jastrow of nj_runs/I/nj_state.npz,
# joint SR (49 base + 896 neural parameters, 16 iterations), average 8-15, paired comparison vs the verified SJB state (3 seeds),
# 2 direct measures, export, official verifier (logpsi-check, 2 seeds, combine) in ab/I/best/.
I=$1; C=$2; S=/workspace/hubbard/heg/sjb; D=$S/ab/$I; INST=/workspace/hubbard/heg/inst/HEG2D_$I.json; V=/workspace/hubbard/verifier/op_verify.py
cd $D; . /workspace/hubbard/venv/bin/activate; export NUMBA_NUM_THREADS=2 HEG_INSTANCE=$INST JAX_PLATFORMS=cpu
python - <<'EOF'
import numpy as np
b = np.load('s3_avg.npz'); n = np.load('/workspace/hubbard/heg/sjb/nj_runs/' + __import__('os').environ['HEG_INSTANCE'].split('HEG2D_')[1][:-5] + '/nj_state.npz')
np.savez('start_best.npz', uc=b['uc'], ec=b['ec'], p=b['p'], w=n['w'], bb=n['bb'], a=n['a'], ends=n['ends'])
EOF
taskset -c $C python $S/nj_joint.py train --init start_best.npz --out jb --iters 16 --base all > best.log 2>&1
taskset -c $C python $S/nj_joint.py average --out best_state.npz $(for k in $(seq -f %03g 8 15); do echo jb_$k.npz; done) >> best.log 2>&1
for s in 31 32 33; do taskset -c $C python $S/nj_joint.py paired --a A_sjb.npz --b best_state.npz --seed $s --out pair_best_$s >> best.log 2>&1; done
mkdir -p best; cd best
taskset -c $C python $S/nj_train.py measure --state ../best_state.npz --seed 9137053 --chains 48 --samples 1024 --burn 16000 --thin 30 --out score_nj1 > score_nj1.log 2>&1
taskset -c $C python $S/nj_train.py export --state ../best_state.npz --out params.npz --configs configs.npz > parity.log 2>&1
cp $S/state_ext.py $S/state_ext_lean.py $S/state_ext_nj.py .
taskset -c $C python $V logpsi-check --instance-file $INST --state jax:state_ext_nj.py:build --params params.npz --configs configs.npz > official_logpsi.log 2>&1
for s in 1 2; do taskset -c $C python $V score --instance-file $INST --state jax:state_ext_nj.py:build --params params.npz --seed $s --min-samples 65536 --out official_seed$s.json > official_seed$s.log 2>&1; done
taskset -c $C python $V combine --instance-file $INST --out official_combined.json official_seed1.json official_seed2.json > official_combine.log 2>&1
echo done >> ../best.log
