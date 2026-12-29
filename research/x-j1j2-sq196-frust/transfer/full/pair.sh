set -eu
: "${INDEX:?Set INDEX to a research-index checkout}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=${HOST_THREADS:-9}
export OMP_WAIT_POLICY=PASSIVE
case "$1" in
  64) cell=pyrochlore-2x2x4_64; first=10942251; second=7040831;;
  96) cell=shuriken_96; first=300429371; second=79627241;;
  *) exit 2;;
esac
python "$INDEX/verify.py" --upstream pair --instance-file "../instances/Heisenberg/${cell}_P.json" \
  --state c:host.so --params "$1/state.dat" --configs "../checks/c-${cell}-70219.npz" \
  --host-chunk 8192 --chunk-size 4096 --seeds "$first" "$second" --dir "${2:-$1/pair}"
