#!/bin/bash
# stop_after.sh N: wait until N samples are saved, then stop my pair (runner first, so it writes no summary) and copy the save.
cd /home/claude/n04/r64t; R=$(pgrep -f "index-frozen2/verify.py pair --instance-file"); S=$(pgrep -f "op_verify.py score .*pair-01/first.json")
while :; do n=$(cut -d' ' -f1 pair-01/first.progress); [ "$n" -ge $1 ] && [ pair-01/first.json.progress.npz -nt pair-01/first.progress ] && break; sleep 3; done
sleep 5; kill -9 $R; kill -9 $S; echo "stopped $(date -u +%FT%TZ) at $n samples, pids $R $S" >> stops.txt
