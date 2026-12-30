#!/bin/bash
set -e
cd "$(dirname "$0")"
python3 cell.py $1 "$2" $3
flock /tmp/build.lock python3 cellproof.py $1
flock /tmp/build.lock python3 floors.py $1
[ -x breaker/check.sh ] && breaker/check.sh $1
