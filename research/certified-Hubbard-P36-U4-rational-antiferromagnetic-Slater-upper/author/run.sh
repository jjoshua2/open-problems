set -euo pipefail
sha256sum -c PRELOCK.sha256
sha256sum -c DESIGN.sha256
python af.py propose > propose.log
sha256sum candidate.json > CANDIDATE.sha256
sha256sum -c CANDIDATE.sha256
python af.py score > score.log
