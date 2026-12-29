#!/bin/sh
# #634 research pair on unreviewed verifier PR #11 (hybrid PT production, accelerated, patched).
# jjoshua2/verifier 0eda27c64799433b63dcb93e4df2633d42c17e5e, frozen checkout /workspace/hub171/verifier-pr11-0eda27c.
cd /workspace/hub171/hybrid634/entry || exit 1
export JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=2 OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python /workspace/hub171/verifier-pr11-0eda27c/run_pair.py \
  --instance-file instance.json --state c:square.so --params square.dat --configs ref-57013.npz \
  --spin-guide state.npz --spin-hybrid --spin-compact --spin-diagnostics \
  --host-chunk 8192 --chunk-size 4096 \
  --seeds 39184721 85620317 --max-hours 90 --dir ../pair-634-hybrid-001
