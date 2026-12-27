#!/bin/bash
# Queue research-stable 2.6 score of the POLY=0.85 18x18 J2=0.6 entry. Research only.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
export PYTHONPATH=/workspace/hubbard/hubbard_sweep/nk_site
I=/workspace/hubbard/qmbl/data/J1J2/square_324_P_0.6.json
PY=/workspace/hubbard/venv/bin/python
V=/workspace/hubbard/verifier-rs26/op_verify.py
echo "waiting $(date +%H:%M:%S)" > rs26_wait.log
exec 9>/tmp/op_verify.lock
flock 9
echo "lock acquired $(date +%H:%M:%S) verifier $(git -C /workspace/hubbard/verifier-rs26 rev-parse --short HEAD)" >> rs26_wait.log
nice -n 19 $PY -u $V score --instance-file $I --state c:libfast.so --params state.bin --host-chunk 256 --seed 1 --min-samples 8192 --progress rs26/score_cpp_seed1_hc256.progress --out rs26/score_cpp_seed1_hc256_s8192.json > rs26/score_cpp_seed1_hc256_s8192.log 2>&1
echo "score exit $? $(date +%H:%M:%S)" >> rs26_wait.log
