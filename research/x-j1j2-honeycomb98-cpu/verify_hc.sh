#!/bin/bash
cd /workspace/x_j1j2_honeycomb98/entry_hc
export INDEX=/workspace/hubbard/research-index PY=/workspace/hubbard/venv/bin/python PYTHONPATH=/workspace/hubbard/hubbard_sweep/nk_site
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
INST=/workspace/hubbard/qmbl/data/J1J2/honeycomb-7x7_98_P_0.2.json
mkdir -p rs24
date > rs24/start
/workspace/x_j1j2_honeycomb98/runmon.sh rs24/probe_cpp.log flock /tmp/op_verify.lock nice -n 19 $PY $INDEX/verify.py probe --instance-file $INST --state c:libfast.so --params state.bin --host-chunk 256 --out rs24/probe_cpp.json
/workspace/x_j1j2_honeycomb98/runmon.sh rs24/logpsi_cpp.log flock /tmp/op_verify.lock nice -n 19 $PY $INDEX/verify.py logpsi-check --instance-file $INST --state c:libfast.so --params state.bin --host-chunk 256 --configs configs.npz --out rs24/logpsi_cpp.json
/workspace/x_j1j2_honeycomb98/runmon.sh rs24/probe_jax.log flock /tmp/op_verify.lock nice -n 19 $PY $INDEX/verify.py probe --instance-file $INST --state jax:state.py:build --params state.npz --out rs24/probe_jax.json
/workspace/x_j1j2_honeycomb98/runmon.sh rs24/score_cpp_seed1.log flock /tmp/op_verify.lock nice -n 19 $PY $INDEX/verify.py score --instance-file $INST --state c:libfast.so --params state.bin --host-chunk 256 --seed 1 --min-samples 8192 --progress rs24/score_cpp_seed1.progress --out rs24/score_cpp_seed1.json
date > rs24/end
