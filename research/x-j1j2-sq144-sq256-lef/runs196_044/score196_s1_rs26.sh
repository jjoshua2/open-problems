#!/bin/bash
# Queued behind /tmp/op_verify.lock. research-stable 2.6 (401432872cd9), research only.
cd /workspace/x_j1j2_sq144/work/research/x-j1j2-sq144-sq256-lef/entry196_06
mkdir -p rs26
export PY=/workspace/hubbard/venv/bin/python PYTHONPATH=/workspace/hubbard/hubbard_sweep/nk_site
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
INST=/workspace/hubbard/qmbl/data/J1J2/square_196_P_0.6.json
V=/workspace/hubbard/verifier-rs26/op_verify.py
git -C /workspace/hubbard/verifier-rs26 rev-parse HEAD > rs26/verifier_rev.txt
date > rs26/score196_queued.start
/workspace/x_j1j2_sq144/runmon.sh rs26/score196_06_cpp_seed1_hc256_s8192.log flock /tmp/op_verify.lock nice -n 19 $PY $V score --instance-file $INST --state c:libfast.so --params state.bin --host-chunk 256 --seed 1 --min-samples 8192 --progress rs26/score196_06_cpp_seed1_hc256.progress --out rs26/score196_06_cpp_seed1_hc256_s8192.json
date > rs26/score196_06.end
