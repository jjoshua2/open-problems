export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 JAX_PLATFORMS=cpu XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" DIM=3 BASIS=rpa6
export PY=/workspace/hubbard/venv/bin/python
echo 1000 > /proc/self/oom_score_adj
