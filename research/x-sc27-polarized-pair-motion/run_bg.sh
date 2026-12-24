#!/bin/bash
# usage: run_bg.sh logfile cmd...   (nice 19, oom adj 1000, 1 thread)
log=$1; shift
cd "$(dirname "$0")"
setsid nohup bash -c 'echo 1000 > /proc/self/oom_score_adj; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; exec nice -n 19 "$@"' _ "$@" > "$log" 2>&1 < /dev/null &
echo started $! $log
