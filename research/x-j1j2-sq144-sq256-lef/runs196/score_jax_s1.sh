#!/bin/bash
cd /workspace/x_j1j2_sq144/work/research/x-j1j2-sq144-sq256-lef/entry256_06
export INDEX=/workspace/hubbard/research-index PY=/workspace/hubbard/venv/bin/python PYTHONPATH=/workspace/hubbard/hubbard_sweep/nk_site
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
INST=/workspace/hubbard/qmbl/data/J1J2/square_256_P_0.6.json
mv rs24/score_cpp_seed1_s8192.log rs24/score_cpp_seed1_s8192_oomkilled.log
date > rs24/score_jax_seed1.start
/workspace/x_j1j2_sq144/runmon.sh rs24/score_jax_seed1_s8192.log flock /tmp/op_verify.lock nice -n 19 $PY $INDEX/verify.py score --instance-file $INST --state jax:state.py:build --params state.npz --seed 1 --min-samples 8192 --progress rs24/score_jax_seed1.progress --out rs24/score_jax_seed1_s8192.json
date > rs24/score_jax_seed1.end
