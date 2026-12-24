#!/bin/bash
# usage: score_one.sh rs packaged_dir tag [seed]  -- one verifier v1.14.3 score, run strictly alone
rs=$1; S=$(realpath $2); tag=$3; seed=${4:-1}
cd $(dirname $0)
if pgrep -f op_verify.py > /dev/null; then echo "another op_verify running"; pgrep -af op_verify; exit 1; fi
( echo 1000 > /proc/self/oom_score_adj; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
  echo "START $tag $(date)" >> scores.out
  nice -n 19 /workspace/hubbard/venv/bin/python /workspace/x_dense_3d_14_38/verifier1143/op_verify.py score --instance-file /workspace/hubbard/qmbl/data/HEG3D/sc_19_P_19_0_$rs.json --state jax:$S/state.py:build --params $S/params.npz --seed $seed --out score_${tag}_seed$seed.json --progress score_${tag}_seed$seed.progress > score_${tag}_seed$seed.log 2>&1
  echo "END $tag rc=$? $(date)" >> scores.out )
