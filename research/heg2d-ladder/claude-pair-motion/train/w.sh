#!/bin/bash
# w.sh SECONDS : restarts the queue if a restart of the machine ended it, waits (returns early when a stage ends), shows the newest line
cd /home/claude/pm
up(){ pgrep -f "bash $1.sh" >/dev/null || { setsid nohup bash $1.sh >/dev/null 2>&1 & sleep 1; echo "restarted $1"; }; }
lane(){ pgrep -f "bash lane.sh $1" >/dev/null || { setsid nohup bash lane.sh $1 >/dev/null 2>&1 & sleep 1; echo "restarted lane $1"; }; }
up sync; [ -f r/114b50/score2.json ] || lane a; [ -f r/114b30/score2.json ] || lane b
n(){ ls r/*/*.done 2>/dev/null | wc -l; }; a=$(n); e=$((SECONDS+$1)); while [ $SECONDS -lt $e ] && [ $(n) = $a ]; do sleep 5; done
l=$(ls -t r/*/*.log | grep -v "^r/[^/]*.log" | head -1); echo "$l: $(tail -1 $l | cut -c1-150)"; tail -qn 1 r/114b*.log; date -u +%H:%M
