#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1 JAX_ENABLE_X64=true JAX_PLATFORMS=cpu
V=$(realpath "$1")
case "$SITES" in
    64) instance=pyrochlore-2x2x4_64_P ;;
    96) instance=shuriken_96_P ;;
    *) exit 2 ;;
esac
case "$SITES-$ARM" in
    64-2) a=7764201 ;;
    96-1) a=7796101 ;;
    96-2) a=7796201 ;;
    *) echo "outside this assessment" >&2; exit 2 ;;
esac
python "$V/run_pair.py" --instance-file "$V/instances/Heisenberg/$instance.json" \
    --state c:fast.so --params "host-$SITES-$ARM.dat" --configs "ref-$SITES-$ARM.npz" \
    --spin-guide "guide$SITES.npz" --spin-hybrid --spin-compact --spin-diagnostics \
    --host-chunk 8192 --chunk-size 4096 --seeds "$a" "$((a+1))" --max-hours 4 --dir "pair-$SITES-$ARM"
