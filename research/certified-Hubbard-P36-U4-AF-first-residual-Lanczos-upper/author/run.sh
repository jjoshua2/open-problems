set -euo pipefail
sha256sum -c PRELOCK.sha256
sha256sum -c INPUT.sha256
python -u residual.py moments > moments.log 2>&1
sha256sum characters.tsv metric.tsv scale.txt residual.tsv matrices.tsv moments.json > MOMENTS.sha256
sha256sum -c MOMENTS.sha256
python -u residual.py propose > propose.log 2>&1
sha256sum tau.json > CANDIDATE.sha256
sha256sum -c CANDIDATE.sha256
python -u residual.py score > score.log 2>&1
