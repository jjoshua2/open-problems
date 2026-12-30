set -euo pipefail
sha256sum -c PRELOCK.sha256
sha256sum -c INPUT.sha256
python -u cisd.py prepare > prepare.log 2>&1
sha256sum support.tsv warm-control.json > SUPPORT.sha256
sha256sum -c SUPPORT.sha256
python -u cisd.py solve > solve.log 2>&1
sha256sum native.npz q.txt warm-v0.npy solve-receipt.json > CANDIDATE.sha256
sha256sum -c CANDIDATE.sha256
python -u cisd.py score > score.log 2>&1
