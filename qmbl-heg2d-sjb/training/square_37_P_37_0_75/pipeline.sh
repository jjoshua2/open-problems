#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# pipeline.sh INSTANCE INIT CORES THREADS [skip_sjb]
#   SJB stage 1+2 (sjb_vmc.py) -> checkpoint average -> neural-Jastrow stage 1+2 (nj_train.py) -> average -> 2 numba
#   measurements -> export for the verifier -> official verifier (logpsi-check, 2 seeds x 65536, combine).
#   skip_sjb=1: INIT is already a trained SJB state (final_state.npz); start at the neural stage.
set -e
I=$1; INIT=$2; C=$3; T=$4; SKIP=$5
S=/workspace/hubbard/heg/sjb; INST=/workspace/hubbard/heg/inst/HEG2D_$I.json; V=/workspace/hubbard/verifier/op_verify.py
. /workspace/hubbard/venv/bin/activate
export NUMBA_NUM_THREADS=$T HEG_INSTANCE=$INST JAX_PLATFORMS=cpu
R="taskset -c $C python"
D=$S/nj_runs/$I; mkdir -p $D; cd $D
echo "start $(date)"
if [ "$SKIP" != "1" ]; then
  $R $S/sjb_vmc.py train --init $INIT --out s1 --iters 30 --chains 24 --samples 192 --thin 16 --reg .025 --trust .10 --rate 25 > s1.log 2>&1
  $R $S/sjb_vmc.py train --init s1_029.npz --out s2 --iters 25 --chains 40 --samples 640 --thin 16 --reg .005 --trust .045 --rate 140 --burn 1500 --burn0 1500 --seed 7 > s2.log 2>&1
  $R $S/sjb_vmc.py average --out sjb_state.npz $(for k in $(seq -f %03g 12 24); do echo s2_$k.npz; done) > avg.log 2>&1
  echo "sjb done $(date)"
else
  cp $INIT sjb_state.npz
fi
$R $S/nj_train.py train --init sjb_state.npz --out n1 --iters 24 --chains 24 --samples 128 --readout-iters 6 > n1.log 2>&1
$R $S/nj_train.py average --base sjb_state.npz --out n1_avg.npz $(for k in $(seq -f %03g 16 23); do echo n1_$k.npz; done) >> avg.log 2>&1
$R $S/nj_train.py train --init n1_avg.npz --out n2 --iters 24 --chains 32 --samples 256 --burn 10000 --thin 20 --rate 120 --reg .045 --trust .035 --readout-iters 0 --seed 132809 > n2.log 2>&1
$R $S/nj_train.py average --base sjb_state.npz --out nj_state.npz $(for k in $(seq -f %03g 16 23); do echo n2_$k.npz; done) >> avg.log 2>&1
echo "neural done $(date)"
$R $S/nj_train.py measure --state nj_state.npz --seed 9137053 --chains 48 --samples 1024 --burn 16000 --thin 30 --out score_nj1 > score_nj1.log 2>&1
$R $S/nj_train.py measure --state nj_state.npz --seed 27182819 --chains 48 --samples 1024 --burn 16000 --thin 30 --out score_nj2 > score_nj2.log 2>&1
$R $S/nj_train.py export --state nj_state.npz --out params.npz --configs configs.npz > parity.log 2>&1
echo "measured $(date)"
cp $S/state_ext.py $S/state_ext_lean.py $S/state_ext_nj.py .
$R $V logpsi-check --instance-file $INST --state jax:state_ext_nj.py:build --params params.npz --configs configs.npz > official_logpsi.log 2>&1
for s in 1 2; do
  $R $V score --instance-file $INST --state jax:state_ext_nj.py:build --params params.npz --seed $s --min-samples 65536 --out official_seed$s.json > official_seed$s.log 2>&1 || true
done
$R $V combine --instance-file $INST --out official_combined.json official_seed1.json official_seed2.json > official_combine.log 2>&1 || true
echo "done $(date)"
