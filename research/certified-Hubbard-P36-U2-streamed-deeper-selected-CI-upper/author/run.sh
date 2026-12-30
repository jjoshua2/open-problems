#!/bin/bash
set -euo pipefail
sha256sum -c INPUT.sha256
test "$(df -B1 --output=avail . | tail -1)" -gt 4294967296
./ci select > select.log 2>&1
sha256sum ranked.tsv buckets.tsv spill.tsv bucket-*-receipt.tsv deep-masks.tsv > SELECTED.sha256
./ci deep > deep-build.log 2>&1
python -u solve.py deep > deep-solve.log 2>&1
sha256sum deep-{q.txt,native.bin,v0.bin,masks.tsv,ptr.bin,ind.bin,val.bin} > DEEP-CANDIDATE.sha256
./ci deep-score > deep-score.log 2>&1
python exact_round.py deep > deep-round.log 2>&1
