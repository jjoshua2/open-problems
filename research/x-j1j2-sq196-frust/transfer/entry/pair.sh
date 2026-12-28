set -eu
: "${INDEX:?Set INDEX to the research-index checkout}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$INDEX/verify.py" --upstream pair --instance-file instance.json --state jax:state.py:build \
  --params state.npz --configs ref-57013.npz --chunk-size 64 --seeds 2014738880 301561991 \
  --dir "${1:-attempt}"
