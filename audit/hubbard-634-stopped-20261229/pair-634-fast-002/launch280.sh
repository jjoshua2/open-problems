#!/bin/sh
# #634 research pair, guided burn + compact second estimator (accelerated).
# --spin-batch omitted: run_pair.py accepts it only for a JAX or Flax state, and this pair uses the equivalent C host.
# research-stable 2.8.0 (fef3811) through the pinned launcher of research-index c2a944cd.
cd /workspace/hub171/pair634 || exit 1
export INDEX=/tmp/ri-hub171 JAX_PLATFORMS=cpu JAX_ENABLE_X64=true
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
exec nice -n 19 /workspace/hub171/venv-rs262/bin/python "$INDEX/verify.py" pair \
  --instance-file instance.json --state c:square.so --params square.dat --configs ref-57013.npz \
  --spin-guide state.npz --spin-compact --host-chunk 8192 --chunk-size 4096 \
  --spin-diagnostics --seeds 21814739 72853133 --max-hours 90 --dir pair-634-fast-002
