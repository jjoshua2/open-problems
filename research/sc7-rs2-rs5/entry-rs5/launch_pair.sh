#!/bin/sh
# Research-stable 2.9.1 (0cc96966) pair of the frozen sc_7 rs 5 state (X-sc7-rs5-pair-amplitude).
cd "$(dirname "$0")"
export INDEX=/workspace/sc7rs5-index JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python "$INDEX/verify.py" pair \
  --instance-file instance.json --state jax:state.py:build --params params.npz --configs configs.npz \
  --chunk-size 16 --heg-workers 2 --heg-residuals \
  --seeds 70512291 70512293 --max-hours 4 --dir pair-sc7rs5-001
