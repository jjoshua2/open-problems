#!/bin/sh
# Full #634 research pair, research-stable 2.7.1 (26ecd95d) via frozen index snapshot e0d56272.
cd /workspace/hub171/pair634 || exit 1
export INDEX=/tmp/ri-hub171-271 JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python "$INDEX/verify.py" pair \
  --instance-file instance.json --state c:square.so --params square.dat --configs ref-57013.npz \
  --spin-guide state.npz --chunk-size 4096 --host-chunk 8192 \
  --seeds 21814739 72853133 --max-hours 90 --dir pair-634-guided-001
