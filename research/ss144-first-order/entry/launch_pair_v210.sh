#!/bin/sh
# Fresh research-stable 2.10.0 (248067cf) pair of the same frozen first-order state after the
# 2026-12-29 22:19 ET machine restart killed pair-ss144-001 (2.9.1, burn 1280/4096, no checkpoint).
# Frozen index checkout /workspace/ss144-recover/ri-run at 61404f3aa654c148543aa18870b173b17e8d09c1.
# Default automatic features on (progress saves, host dedup, compact second estimator, diagnostics).
# No guide/hybrid. If killed, rerun THIS SAME script unchanged: it resumes from pair-ss144-002.
cd "$(dirname "$0")"
export INDEX=/workspace/ss144-recover/ri-run JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
exec nice -n 19 taskset -c 0-3 /workspace/hub171/venv-rs262/bin/python "$INDEX/verify.py" pair \
  --instance-file instance.json --state c:libfast.so --params state.bin --configs configs.npz \
  --host-chunk 8192 --chunk-size 4096 \
  --seeds 51440731 88210963 --max-hours 30 --dir pair-ss144-002
