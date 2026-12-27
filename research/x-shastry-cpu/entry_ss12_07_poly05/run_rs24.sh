#!/bin/bash
# Waits for /tmp/op_verify.lock, then probe + score (research-stable 2.4) of the POLY=0.5 state. Research only.
cd "$(dirname "$0")"
export INDEX=/workspace/hubbard/research-index PY=/workspace/hubbard/venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
export PYTHONPATH=/workspace/hubbard/hubbard_sweep/nk_site
I=/workspace/hubbard/verifier/instances/ShastrySutherland/square_144_P_J0.7_Jd1.json
echo "waiting $(date +%H:%M:%S)" > rs24_wait.log
exec 9>/tmp/op_verify.lock
flock 9
echo "lock acquired $(date +%H:%M:%S) index $(git -C $INDEX rev-parse --short HEAD)" >> rs24_wait.log
$PY $INDEX/verify.py --pins > rs24_pins.txt 2>&1
nice -n 19 $PY $INDEX/verify.py probe --instance-file $I --state jax:state.py:build --params state.npz --out probe_jax.json > probe_jax.log 2>&1; echo "probe jax exit $?" >> rs24_wait.log
nice -n 19 $PY $INDEX/verify.py probe --instance-file $I --state c:libfast.so --params state.bin --host-chunk 256 --out probe_cpp.json > probe_cpp.log 2>&1; echo "probe cpp exit $?" >> rs24_wait.log
nice -n 19 $PY $INDEX/verify.py logpsi-check --instance-file $I --state c:libfast.so --params state.bin --configs configs.npz > logpsi_cpp.log 2>&1; echo "logpsi cpp exit $?" >> rs24_wait.log
nice -n 19 $PY $INDEX/verify.py score --instance-file $I --state c:libfast.so --params state.bin --host-chunk 256 --seed 1 --min-samples 8192 --progress score_cpp_seed1.progress --out score_cpp_seed1_s8192.json > score_cpp_seed1_s8192.log 2>&1; echo "score exit $? $(date +%H:%M:%S)" >> rs24_wait.log
