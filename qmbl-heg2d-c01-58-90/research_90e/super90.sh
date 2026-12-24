#!/bin/bash
# C-01 90e supervisor: keeps the queued walks alive, restarting them (they resume from ckpt.pkl) after OOM kills.
# Runs at most PAR walks at once. Stop everything with: touch /workspace/c01_58_90/w90_STOP
cd /workspace/c01_58_90
echo 1000 > /proc/self/oom_score_adj
PAR=${PAR:-3}
Q="base w90_base_cont cont 32 101
stack w90_stack_cont cont 32 102
frozen_half w90_fh_cont cont 32 103
stack w90_stack_compr compressed 16 104
base w90_base_compr compressed 16 105"
while true; do
  [ -f w90_STOP ] && exit 0
  n=$(pgrep -fc "walk90_c01.py")
  echo "$Q" | while read tag out start nch seed; do
    [ -z "$tag" ] && continue
    [ -f "$out/STOP" ] && continue
    if ! pgrep -f "walk90_c01.py $tag $out " >/dev/null && ! pgrep -f "run90.sh $tag $out " >/dev/null; then
      if [ $(pgrep -fc "walk90_c01.py") -lt $PAR ]; then
        mkdir -p $out
        echo "[super] (re)launch $tag $out $(date)" >> super90.log
        setsid nohup ./run90.sh $tag $out $start $nch $seed 10 1.2 >/dev/null 2>&1 </dev/null &
        sleep 45
      fi
    fi
  done
  sleep 60
done
