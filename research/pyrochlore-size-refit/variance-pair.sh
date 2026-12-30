#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=PASSIVE
export JAX_ENABLE_X64=true JAX_PLATFORMS=cpu PYTHONUNBUFFERED=1
scorer=$(realpath "$1")
n=$2
case "$n" in
  96) instance=pyrochlore-2x2x6_96_P; seed=8909601; pin=986670bb285847f33a3fe917b9f64bea7a374723 ;;
  *) exit 2 ;;
esac
test "$(git -C "$scorer" rev-parse HEAD)" = "$pin"
sha256sum -c freeze.sha256
sha256sum -c "verify$n.sha256"
python variance-reference.py
bash host.sh
python "$scorer/run_pair.py" --instance-file "$instance.json" --state c:host.so --params "variance96.dat" \
    --configs "variance-ref96.npz" --spin-guide "$n.npz" --spin-hybrid --spin-compact --spin-host-dedup \
    --spin-diagnostics --host-chunk 8192 --chunk-size 4096 --seeds "$seed" "$((seed+1))" \
    --max-hours 4 --dir "pair$n"
