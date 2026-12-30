#!/bin/bash
set -euo pipefail
sha256sum -c STRUCTURAL.sha256
python -u lp-direct.py > lp.log 2>&1
test -f q.txt
sha256sum q.txt lp-frozen.bin > FROZEN.sha256
./envelope exact > exact.log 2>&1
