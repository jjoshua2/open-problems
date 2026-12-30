#!/bin/bash
set -euo pipefail
./envelope preflight > preflight.log 2>&1
./envelope build > build.log 2>&1
sha256sum envelope.tsv histograms.tsv aux-map.tsv csr-{ind,val,ptr}.bin > STRUCTURAL.sha256
python lp.py > lp.log 2>&1
if [ -f q.txt ]; then
 sha256sum q.txt lp-frozen.bin > FROZEN.sha256
 ./envelope exact > exact.log 2>&1
fi
