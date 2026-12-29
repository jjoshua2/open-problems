#!/bin/sh
# Frozen research pair of the #604 state, research-stable 2.7.1
cd "$(dirname "$0")/entry" || exit 1
export INDEX=/tmp/ri-hub172 QMBL_BUILD_DIR=/workspace/hub172/build JAX_PLATFORMS=cpu OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python "$INDEX/verify.py" pair \
  --instance-file instance.json --state python:host_state.py:build --params state.npz \
  --configs configs.npz --chunk-size 32768 --host-chunk 65536 \
  --seeds 604172101 604172102 --dir ../pair-604-001
