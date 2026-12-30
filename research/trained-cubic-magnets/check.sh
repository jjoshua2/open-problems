#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1 JAX_ENABLE_X64=true JAX_PLATFORMS=cpu
V=$(realpath "$1")
case "$SITES" in
    64) instance=pyrochlore-2x2x4_64_P ;;
    96) instance=shuriken_96_P ;;
    *) exit 2 ;;
esac
for arm in 1 2 3; do
    host=host
    if [ "$arm" -lt 3 ]; then host=fast; fi
    python "$V/op_verify.py" logpsi-check --instance-file "$V/instances/Heisenberg/$instance.json" \
      --state c:"$host".so --params "host-$SITES-$arm.dat" --configs "ref-$SITES-$arm.npz"
done
