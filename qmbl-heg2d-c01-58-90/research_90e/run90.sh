#!/bin/bash
# restart wrapper: reruns walk90_c01.py (resumes from ckpt.pkl) if it dies, until MAXBLOCKS reached or STOP file exists
cd /workspace/c01_58_90
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
echo 1000 > /proc/self/oom_score_adj
out=$2
for i in $(seq 1 200); do
  [ -f "$out/STOP" ] && break
  nice -n 19 /workspace/hubbard/venv/bin/python -u walk90_c01.py "$@" >> "$out.log" 2>&1
  rc=$?
  echo "[wrapper] exit rc=$rc try $i $(date)" >> "$out.log"
  grep -q "Traceback" <(tail -5 "$out.log") && break
  sleep 20
done
