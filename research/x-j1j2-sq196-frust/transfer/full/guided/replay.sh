# Run from transfer/full. Set V to the absolute path of the tested research verifier.
set -eu
: "${V:?set V to the verifier root}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=9 OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1
case "$1" in
  64) cell=pyrochlore-2x2x4_64; first=181106452; second=181106457;;
  96) cell=shuriken_96; first=181109672; second=181109683;;
  *) exit 2;;
esac
python "$V/run_pair.py" --instance-file "../instances/Heisenberg/${cell}_P.json" \
  --state c:host.so --params "$1/state.dat" --configs "../checks/c-${cell}-70219.npz" \
  --spin-guide "../checks/c-${cell}-70219-weights.npz" --spin-compact --spin-diagnostics \
  --host-chunk 8192 --chunk-size 4096 --seeds "$first" "$second" --max-hours 4 --dir "$2"
