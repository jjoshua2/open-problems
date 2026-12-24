#!/bin/bash
# Resume a checkpointed job until its log says done (restarts after OOM kills). Usage: resume_loop.sh LOG CMD...
log=$1; shift
for try in $(seq 1 40); do
  if tail -n 3 "$log" | grep -q '^done\|fixed\|saved'; then exit 0; fi
  echo 1000 > /proc/self/oom_score_adj
  echo "[resume_loop $(date +%T) try $try] $*" >> "$log"
  nice -n 19 "$@" >> "$log" 2>&1
  sleep 30
done
