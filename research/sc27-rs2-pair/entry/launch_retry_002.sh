#!/bin/sh
# Technical retry of the interrupted pair-sc27rs2-001 (box restart 22:19 ET Dec 29, 2026; HEG has no
# lattice recovery). Policy: keep the exact starting revision (research-stable c33ce403, index fe07f877
# verifier files), original seeds, flags and time limit, in a NEW directory. Full pair; no card splicing.
cd "$(dirname "$0")"
export INDEX=/workspace/sc27-index-latest JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python "$INDEX/verify.py" pair \
  --instance-file instance.json --state jax:state.py:build --params params.npz --configs configs.npz \
  --chunk-size 16 --heg-workers 2 --heg-residuals \
  --seeds 27212291 27212293 --max-hours ${MAX_HOURS:-12} --dir pair-sc27rs2-002
