#!/bin/bash
set -euo pipefail
sha256sum -c PRELOCK.sha256
for arm in ctrl transfer; do
 echo "ARM start $arm $(date -u +'%FT%TZ')"
 (cd "$arm"; bash run.sh)
 echo "ARM done $arm $(date -u +'%FT%TZ')"
done
python gate.py
