#!/bin/bash
# Research-only checks with research-stable 2.6 (401432872cd9). Waits for /tmp/op_verify.lock.
set -u
cd "$(dirname "$0")"
PY=/workspace/hubbard/venv/bin/python
V=/workspace/hubbard/verifier-rs26/op_verify.py
INST=/workspace/hubbard/qmbl/data/Heisenberg/kagome-20x20_1200_P.json
export PYTHONPATH=/workspace/hubbard/hubbard_sweep/nk_site
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu
exec 9>/tmp/op_verify.lock
flock 9
echo "start $(date)" > rs26.log
nice -n 19 $PY $V probe --instance-file "$INST" --state c:libfast.so --params state.bin --host-chunk 256 --out probe_cpp.json >> rs26.log 2>&1
echo "probe exit $?" >> rs26.log
nice -n 19 $PY $V logpsi-check --instance-file "$INST" --state c:libfast.so --params state.bin --configs configs.npz --out logpsi_cpp.json >> rs26.log 2>&1
echo "logpsi exit $?" >> rs26.log
nice -n 19 $PY $V score --instance-file "$INST" --state c:libfast.so --params state.bin --host-chunk 256 --spin-batch 32 --seed 1 --min-samples 8192 --out score_cpp_seed1.json >> rs26.log 2>&1
echo "score exit $? $(date)" >> rs26.log
