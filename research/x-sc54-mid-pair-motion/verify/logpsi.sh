#!/bin/bash
# logpsi.sh name : verifier v1.14.3 logpsi-check of states/packaged/<name> (cell from name rs suffix)
D=/workspace/x_sc54_mid/wt/research/x-sc54-mid-pair-motion; V=/workspace/x_dense_3d_14_38/verifier1143
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"; echo 1000 > /proc/self/oom_score_adj
name=$1; rs=${name##*rs}; S=$D/states/packaged/$name
cd $S; nice -n 19 /workspace/hubbard/venv/bin/python $V/op_verify.py logpsi-check --instance-file /workspace/hubbard/qmbl/data/HEG3D/sc_54_P_27_27_$rs.json --state jax:state.py:build --params $S/params.npz --configs $S/configs.npz > $D/verify/logpsi_$name.log 2>&1; echo "exit $?" >> $D/verify/logpsi_$name.log
