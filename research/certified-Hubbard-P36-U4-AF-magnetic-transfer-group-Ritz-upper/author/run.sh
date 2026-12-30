set -euo pipefail
sha256sum -c PRELOCK.sha256
sha256sum -c INPUT.sha256
python -u group.py project > project.log 2>&1
sha256sum groups.tsv projected.json > PROJECTED.sha256
sha256sum -c PROJECTED.sha256
python -u group.py propose > propose.log 2>&1
sha256sum ritz-native.npz scalar.json > CANDIDATE.sha256
sha256sum -c CANDIDATE.sha256
python -u group.py score > score.log 2>&1
