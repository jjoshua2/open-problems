#!/bin/sh
# Research-stable 2.9.1 pair of the frozen first-order state. Index f3976efab534da6470db86e9de407e7320c9b028 plus claim commit.
cd "$(dirname "$0")"
export INDEX=/tmp/ri-next-idx-20261229 JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python "$INDEX/verify.py" pair \
  --instance-file instance.json --state c:libfast.so --params state.bin --configs configs.npz \
  --host-chunk 8192 --chunk-size 4096 --spin-diagnostics \
  --seeds 51440731 88210963 --max-hours 30 --dir pair-ss144-001
