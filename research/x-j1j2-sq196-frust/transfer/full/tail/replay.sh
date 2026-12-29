#!/usr/bin/env bash
# From transfer/full. V is the absolute verifier checkout.
set -eu
: "${V:?set V to the pinned verifier root}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=9 OMP_WAIT_POLICY=PASSIVE PYTHONUNBUFFERED=1
opts=()
case "$1" in
    ordinary) seed=319628073;;
    guided) seed=319628107; opts=(--spin-guide ../checks/c-shuriken_96-70219-weights.npz);;
    *) exit 2;;
esac
mkdir "$2"
python "$V/op_verify.py" score --instance-file ../instances/Heisenberg/shuriken_96_P.json \
    --state c:host.so --params 96/state.dat --host-chunk 8192 --chunk-size 4096 \
    --second --spin-compact --spin-chains 64 --min-samples 262144 --seed "$seed" \
    --spin-trace --abort-report "$2/report.json" --out "$2/score.json" \
    --max-hours 4 "${opts[@]}"
