#!/bin/bash
# score.sh rs : verifier v1.14.3 score, seed 1, of the packaged theory state theory/states/sc_54_P_27_27_<rs>. Run only when no other op_verify score is running.
D=/workspace/x_sc54_dense/repo/research/x-sc54-dense-records/theory; V=/workspace/x_dense_3d_14_38/verifier1143
cd $D/qmbl-heg3d-pair-amplitude; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
echo 1000 > /proc/self/oom_score_adj
rs=$1; S=$D/states/sc_54_P_27_27_$rs; I=/workspace/hubbard/qmbl/data/HEG3D/sc_54_P_27_27_$rs.json
if pgrep -f "op_verify.py score" > /dev/null; then echo "another op_verify score running; not starting"; pgrep -af "op_verify.py score"; exit 3; fi
nice -n 19 /workspace/hubbard/venv/bin/python $V/op_verify.py score --instance-file $I --state jax:state.py:build --params $S/params.npz --seed 1 --out $D/verify/score_$rs_seed1.json > $D/verify/score_$rs_seed1.log 2>&1
echo SCORE $rs $(date)
