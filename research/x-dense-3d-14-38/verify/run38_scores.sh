#!/bin/bash
# sequential verifier v1.14.3 scores of sc_38 rs 0.5, 1, 2 (seed 1, 65,536 samples), one at a time
D=/workspace/x_dense_3d_14_38/repo/research/x-dense-3d-14-38; V=/workspace/x_dense_3d_14_38/verifier1143
cd $D
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
echo 1000 > /proc/self/oom_score_adj
for rs in 0.5 1 2; do
  S=states/sc_38_P_19_19_$rs; I=/workspace/hubbard/qmbl/data/HEG3D/sc_38_P_19_19_$rs.json
  echo "START $rs $(date)" >> verify/run38_scores.out
  nice -n 19 /workspace/hubbard/venv/bin/python $V/op_verify.py score --instance-file $I --state jax:state.py:build --params $S/params.npz --seed 1 --out verify/score_38_${rs}_seed1.json --progress verify/score_38_${rs}_seed1.progress > verify/score_38_${rs}_seed1.log 2>&1
  echo "END $rs rc=$? $(date)" >> verify/run38_scores.out
done
