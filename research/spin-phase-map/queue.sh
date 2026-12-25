#!/bin/sh
while pgrep -f "scan.py 20 20" >/dev/null || pgrep -f sweep.sh >/dev/null; do sleep 3; done
python3 scan.py 12 20 held > held.log 2>&1
python3 scan.py 24 24 held >> held.log 2>&1
python3 scan.py 24 24 big24 > big24.log 2>&1
