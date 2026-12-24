#!/bin/bash
# run.sh rs : logpsi-check then full verifier v1.14.3 score, seed 1, 65,536 samples
D=/workspace/x_sc14_very_dense/repo/research/x-sc14-very-dense; V=/workspace/x_dense_3d_14_38/verifier1143
cd $D; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu
echo 1000 > /proc/self/oom_score_adj
rs=$1; S=states/sc_14_P_7_7_$rs; I=/workspace/hubbard/qmbl/data/HEG3D/sc_14_P_7_7_$rs.json
nice -n 19 /workspace/hubbard/venv/bin/python $V/op_verify.py logpsi-check --instance-file $I --state jax:state.py:build --params $S/params.npz --configs $S/configs.npz > verify/logpsi_$rs.log 2>&1
nice -n 19 /workspace/hubbard/venv/bin/python $V/op_verify.py score --instance-file $I --state jax:state.py:build --params $S/params.npz --seed 1 --out verify/score_${rs}_seed1.json --progress verify/score_${rs}_seed1.progress > verify/score_${rs}_seed1.log 2>&1
echo SCORE $rs $(date)
