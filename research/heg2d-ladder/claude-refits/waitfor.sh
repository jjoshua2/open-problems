#!/bin/bash
# bash waitfor.sh SECONDS PATTERN : returns when a new line matching PATTERN shows up in any cell's log, or after SECONDS
n=$(cat /home/claude/runs/*.out | grep -c -E "$2"); for i in $(seq $(($1/5))); do sleep 5; [ $(cat /home/claude/runs/*.out | grep -c -E "$2") -gt $n ] && break; done
for f in $(ls -t /home/claude/runs/*.out | head -2); do grep -E "round|sampled|^all|linear\+eta|combined|final" $f | tail -${3:-4} | cut -c1-260; done; ls /home/claude/runs/*.fail 2>/dev/null
