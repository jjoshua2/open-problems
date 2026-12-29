# Research diagnostic with the real 4096 warm-up sweeps and reduced chains.
set -eu
: "${INDEX:?Set INDEX to a research-index checkout}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
case "$1" in
  64) cell=pyrochlore-2x2x4_64; seed=75024911;;
  96) cell=shuriken_96; seed=184114709;;
  *) exit 2;;
esac
out=${2:-$1/warm.json}
test ! -e "$out"
python "$INDEX/verify.py" score --instance-file "../instances/Heisenberg/${cell}_P.json" \
  --state c:host.so --params "$1/state.dat" --second --spin-chains 16 --spin-burn 4096 \
  --host-chunk 8192 --chunk-size 2048 --min-samples 16384 --seed "$seed" --max-hours 4 --out "$out"
