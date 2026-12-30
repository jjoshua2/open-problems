#!/bin/bash
set -euo pipefail
sha256sum -c PRELOCK.sha256
python -u verify_inputs.py > verify.log
python -u af.py propose > parent-propose.log 2>&1
sha256sum parent-candidate.json > PARENT-CANDIDATE.sha256
sha256sum -c PARENT-CANDIDATE.sha256
python -u af.py score > parent-score.log 2>&1
sha256sum parent-exact.json sites.tsv bonds.tsv > PARENT-EXACT.sha256
sha256sum -c PARENT-EXACT.sha256
python -u residual.py moments > moments.log 2>&1
sha256sum characters.tsv metric.tsv scale.txt residual.tsv matrices.tsv moments.json > MOMENTS.sha256
sha256sum -c MOMENTS.sha256
python -u residual.py propose > propose.log 2>&1
sha256sum tau.json > CANDIDATE.sha256
sha256sum -c CANDIDATE.sha256
python -u residual.py score > score.log 2>&1
