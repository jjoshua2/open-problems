#!/bin/bash
# when the stage transitions, ck.old holds the converged state of the finished chi stage — snapshot it
OUT=/tmp/b2tj/hp/hub4x16_U8.0_n56_ysnake
mkdir -p /tmp/b2tj/hp/snaps
prev=""
while true; do
  # read current sweep number and chi from state.json
  cur=$(python3 -c "
import json
try:
  st=json.load(open('$OUT/state.json'))
  d,e=st['log'][-1]
  print(d, st['done'])
except Exception: print('0 0')" 2>/dev/null)
  chi=$(echo $cur | awk '{print $1}')
  done=$(echo $cur | awk '{print $2}')
  # stage transition detected when chi increases; ck.old then holds the previous converged stage
  if [ "$chi" != "$prev" ] && [ -n "$prev" ] && [ "$prev" != "0" ]; then
    if [ ! -d /tmp/b2tj/hp/snaps/chi$prev ]; then
      mkdir -p /tmp/b2tj/hp/snaps/chi$prev
      cp -r $OUT/ck.old/* /tmp/b2tj/hp/snaps/chi$prev/ 2>/dev/null && echo "snapshotted converged chi$prev at $(date +%H:%M)"
    fi
  fi
  prev=$chi
  sleep 60
done
