#!/bin/bash
cd /workspace/c01_58_90/final_e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS='--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1' JAX_PLATFORMS=cpu
echo 1000 > /proc/self/oom_score_adj
MAXS=${MAXS:-100000}
for i in $(seq 1 50); do
  [ -f E_STOP ] && break
  echo "[erun] start try $i $(date)" >> e_plateau.run.log
  nice -n 19 /workspace/hubbard/venv/bin/python -u ../energy90.py plateau_ordered.npz e_plateau 0 1 stack,frozen_half $MAXS >> e_plateau.run.log 2>&1
  rc=$?
  echo "[erun] exit rc=$rc $(date)" >> e_plateau.run.log
  grep -q 'worker done' e_plateau.run.log && break
  grep -q Traceback <(tail -5 e_plateau.run.log) && break
  sleep 10
done
echo "[erun] finished $(date)" >> e_plateau.run.log
