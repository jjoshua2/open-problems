#!/bin/bash
# usage: runrss.sh logfile cmd...   runs niced, records peak RSS (kB) of the child
log=$1; shift
nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 "$@" > $log 2>&1 &
p=$!; peak=0
while kill -0 $p 2>/dev/null; do r=$(awk '/VmHWM/{print $2}' /proc/$p/status 2>/dev/null); [ -n "$r" ] && [ "$r" -gt "$peak" ] && peak=$r; sleep 1; done
wait $p; echo "exit $? peak_rss_kb $peak" >> $log
