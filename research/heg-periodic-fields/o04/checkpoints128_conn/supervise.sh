#!/bin/bash
# Restart checkpointed 128e connected-profile jobs if they are killed (e.g. OOM), until all 8 outputs exist.
cd /workspace/o04_phase_rs30/research/heg-periodic-fields
export PYTHONPATH=o04:competition:lowq:spinfit:spectra:joint:response:exchange:lattice OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
KEYS="LPM30_0 LPM31_0 LPM32_0 LPM33_0 Lstripe30_0 Lstripe31_0 Lstripe32_0 Lstripe33_0"
MAXPAR=3
while true; do
  left=0
  running=$(pgrep -fc "run_ckpt.py" )
  for k in $KEYS; do
    [ -f o04/banks/dconn$k.npz ] && continue
    left=$((left+1))
    if ! pgrep -f "run_ckpt.py $k\$" >/dev/null; then
      if [ "$running" -lt "$MAXPAR" ]; then
        avail=$(awk '/MemAvailable/ {print $2}' /proc/meminfo)
        if [ "$avail" -gt 4000000 ]; then
          (echo 1000 > /proc/self/oom_score_adj; exec nice -n 19 /workspace/hubbard/venv/bin/python -u /workspace/o04_conn_ckpt/run_ckpt.py $k >> /workspace/o04_conn_ckpt/log_$k.txt 2>&1) &
          echo "$(date) start $k" >> /workspace/o04_conn_ckpt/supervise.log
          running=$((running+1))
          sleep 5
        fi
      fi
    fi
  done
  [ "$left" -eq 0 ] && { echo "$(date) all done" >> /workspace/o04_conn_ckpt/supervise.log; break; }
  sleep 20
done
