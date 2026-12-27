#!/bin/bash
# waits for the verifier lock, then probe + logpsi-check (C++ and JAX) for entry196_06
cd /workspace/x_j1j2_sq144/work/research/x-j1j2-sq144-sq256-lef/entry196_06
mkdir -p rs24
export INDEX=/workspace/hubbard/research-index PY=/workspace/hubbard/venv/bin/python PYTHONPATH=/workspace/hubbard/hubbard_sweep/nk_site
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
INST=/workspace/hubbard/qmbl/data/J1J2/square_196_P_0.6.json
M=/workspace/x_j1j2_sq144/runmon.sh
date > rs24/queued.start
$M rs24/probe_cpp.log flock /tmp/op_verify.lock nice -n 19 $PY $INDEX/verify.py probe --instance-file $INST --state c:libfast.so --params state.bin --seed 1 --out rs24/probe_cpp.json
$M rs24/probe_jax.log flock /tmp/op_verify.lock nice -n 19 $PY $INDEX/verify.py probe --instance-file $INST --state jax:state.py:build --params state.npz --seed 1 --out rs24/probe_jax.json
$M rs24/logpsi_cpp.log flock /tmp/op_verify.lock nice -n 19 $PY $INDEX/verify.py logpsi-check --instance-file $INST --state c:libfast.so --params state.bin --configs configs.npz --out rs24/logpsi_cpp.json
$M rs24/logpsi_jax.log flock /tmp/op_verify.lock nice -n 19 $PY $INDEX/verify.py logpsi-check --instance-file $INST --state jax:state.py:build --params state.npz --configs configs.npz --out rs24/logpsi_jax.json
date > rs24/checks.end
