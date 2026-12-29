# Independent corrected-warm-up path in the research environment.
set -eu
: "${INDEX:?Set INDEX to the research-index checkout}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$INDEX/verify.py" pair --instance-file instance.json --state jax:state.py:build \
  --params state.npz --configs ref-57013.npz --chunk-size 64 --spin-batch 64 \
  --seeds 21814739 72853133 --dir "${1:-corrected}"
