#!/bin/bash
# relaunch O-08 checkpointed jobs if they are not running (e.g. after an OOM kill)
cd /workspace/o08_26_rs50
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" JAX_PLATFORMS=cpu
echo 1000 > /proc/self/oom_score_adj
PY=/workspace/hubbard/venv/bin/python
for s in uniform crystal compressed; do
  c=1.0; [ $s = compressed ] && c=0.25
  if ! pgrep -f "direct.py --start $s " >/dev/null; then
    setsid nohup nice -n 19 $PY -u direct.py --start $s --c $c --outdir pilot_$s --chains 16 --blocks 40 --records-per-block 5 --sweeps-per-record 2 --seed 11 --max-wall-s 20000 >> pilot_$s.log 2>&1 < /dev/null &
    echo "relaunched direct $s"
  fi
done
if ! pgrep -f "energy_blocks_rr.py" >/dev/null; then
  setsid nohup nice -n 19 $PY -u energy_blocks_rr.py --rundirs pilot_uniform pilot_crystal pilot_compressed --stride 2 --chunk 4 --follow --max-wall-s 20000 >> energy_blocks_rr.log 2>&1 < /dev/null &
  echo "relaunched energy_blocks_rr"
fi
