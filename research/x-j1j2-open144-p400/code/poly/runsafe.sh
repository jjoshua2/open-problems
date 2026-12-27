#!/bin/bash
# usage: runsafe.sh logfile cmd...   (no oom_score_adj bump, so a box-wide OOM is less likely to pick this job)
log="$1"; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 JAX_PLATFORMS=cpu
nice -n 19 "$@" > "$log" 2>&1 &
pid=$!; echo $pid > "${log%.log}.pid"; peak=0
while kill -0 $pid 2>/dev/null; do
  rss=$(awk '/VmRSS/{print $2}' /proc/$pid/status 2>/dev/null || echo 0)
  if [ "${rss:-0}" -gt "$peak" ]; then peak=$rss; fi
  sleep 0.5
done
wait $pid; echo "exit $? peak_rss_kb $peak" >> "$log"
