#!/bin/bash
# usage: snap_rounds.sh out.npz snapdir train_pid [log]
# copies the joint fit output (rewritten by joint.py after every round) to snapdir/round_XX.npz whenever it changes
out=$1; dir=$2; pid=$3; mkdir -p "$dir"; last=""; k=$(ls "$dir" 2>/dev/null | grep -c round_)
while kill -0 "$pid" 2>/dev/null; do
  if [ -f "$out" ]; then
    m=$(stat -c %Y.%s "$out")
    if [ "$m" != "$last" ]; then sleep 2; k=$((k+1)); cp "$out" "$dir/round_$(printf %02d $k).npz"; last=$m; echo "$(date +%T) snapshot round_$k"; fi
  fi
  sleep 5
done
echo "$(date +%T) training process ended"
