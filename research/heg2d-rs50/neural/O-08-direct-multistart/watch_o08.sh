#!/bin/bash
# O-08 keepalive: every 60 s relaunch any checkpointed O-08 job that is not running; stops after 3 h or when a STOP_WATCH file exists.
cd /workspace/o08_26_rs50
end=$(( $(date +%s) + 10800 ))
while [ $(date +%s) -lt $end ] && [ ! -f STOP_WATCH ]; do
  out=$(./resume_o08.sh); [ -n "$out" ] && echo "$(date +%H:%M:%S) $out" >> watch_o08.log
  sleep 60
done
