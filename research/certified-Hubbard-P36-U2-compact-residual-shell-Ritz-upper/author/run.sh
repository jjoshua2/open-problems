#!/bin/bash
set -euo pipefail
sha256sum -c INPUT.sha256
./compact select > select.log 2>&1
sha256sum ranked.tsv partitions.tsv partition-*-receipt.tsv > SELECTED.sha256
./compact project > project.log 2>&1
sha256sum directions.tsv groups.tsv projected-N.tsv projected-T.tsv > PROJECTED.sha256
python -u ritz.py > ritz.log 2>&1
sha256sum ritz-native.npz scalar-q.txt exact-receipt.json > CANDIDATE.sha256
