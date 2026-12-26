#!/bin/bash
# score.sh rs : verifier v1.14.3 score, seed 1, of theory/states/sc_54_P_27_27_<rs>.
# Short-budget default: MIN_SAMPLES=8192 (set MIN_SAMPLES=65536 to revert to full budget).
D=/workspace/x_sc54_dense/repo/research/x-sc54-dense-records/theory
V=/workspace/x_dense_3d_14_38/verifier1143
MIN_SAMPLES=${MIN_SAMPLES:-8192}
cd "$D/qmbl-heg3d-pair-amplitude" || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
echo 1000 > /proc/self/oom_score_adj
rs=$1
S="$D/states/sc_54_P_27_27_${rs}"
I="/workspace/hubbard/qmbl/data/HEG3D/sc_54_P_27_27_${rs}.json"
if pgrep -f "op_verify.py score" > /dev/null; then echo "another op_verify score running; not starting"; pgrep -af "op_verify.py score"; exit 3; fi
nice -n 19 /workspace/hubbard/venv/bin/python "$V/op_verify.py" score \
  --instance-file "$I" --state jax:state.py:build --params "$S/params.npz" \
  --seed 1 --min-samples "$MIN_SAMPLES" \
  --progress "$D/verify/score_${rs}_s${MIN_SAMPLES}.progress" \
  --out "$D/verify/score_${rs}_seed1_s${MIN_SAMPLES}.json" \
  > "$D/verify/score_${rs}_seed1_s${MIN_SAMPLES}.log" 2>&1
echo "SCORE $rs min_samples=$MIN_SAMPLES $(date)"
