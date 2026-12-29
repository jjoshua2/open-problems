# Run only after preflight on faster hardware, from transfer/entry.
set -eu
: "${INDEX:?Set INDEX to the pinned research index checkout}"
: "${1:?Pass a fresh output directory for the two local upstream scores}"
test ! -e "$1"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=${HOST_THREADS:-9}
export OMP_WAIT_POLICY=PASSIVE
python "$INDEX/verify.py" --upstream pair --instance-file instance.json --state c:square.so \
  --params square.dat --configs ref-57013.npz --host-chunk 8192 --chunk-size 4096 \
  --seeds 2014738880 301561991 --dir "$1"
