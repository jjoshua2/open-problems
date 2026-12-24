export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PY=/workspace/hubbard/venv/bin/python
echo 1000 > /proc/self/oom_score_adj
