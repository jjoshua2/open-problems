#!/bin/bash
# stop the 16x16 lane once both 16x16_0.55 seeds are done, so 16x16_0.52 is not measured
while kill -0 3615437 2>/dev/null; do
  if grep -q '^exit' meas_16x16_0.55_s11.log 2>/dev/null && grep -q '^exit' meas_16x16_0.55_s22.log 2>/dev/null; then
    pkill -P 3615437 2>/dev/null; kill 3615437 2>/dev/null
    # also stop a 0.52 measurement if it started in the gap
    pkill -f 'measure2.py data/16x16_0.52.npz' 2>/dev/null
    date > skip052.done; exit 0
  fi
  sleep 20
done
date > skip052.lane_gone
