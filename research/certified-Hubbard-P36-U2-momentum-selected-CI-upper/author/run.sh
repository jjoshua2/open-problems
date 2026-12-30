#!/bin/bash
set -euo pipefail
sha256sum -c INPUT.sha256
./ci core > core-build.log 2>&1
python -u solve.py core > core-solve.log 2>&1
sha256sum core-{q.txt,native.bin,v0.bin,masks.tsv,ptr.bin,ind.bin,val.bin} > CORE-CANDIDATE.sha256
./ci core-score > core-score.log 2>&1
python exact_round.py core > core-round.log 2>&1
sha256sum core-* CORE-CANDIDATE.sha256 > CORE-COMPLETE.sha256
./ci select > select.log 2>&1
sha256sum ranked.tsv buckets.tsv union-masks.tsv > SELECTED.sha256
./ci union > union-build.log 2>&1
python -u solve.py union > union-solve.log 2>&1
sha256sum union-{q.txt,native.bin,v0.bin,masks.tsv,ptr.bin,ind.bin,val.bin} > UNION-CANDIDATE.sha256
./ci union-score > union-score.log 2>&1
python exact_round.py union > union-round.log 2>&1
