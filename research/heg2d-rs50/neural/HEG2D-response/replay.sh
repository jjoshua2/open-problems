#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
sha256sum -c --quiet SHA256SUMS
sha256sum -c locked.sha256 bridge.sha256 repeat.sha256 scaling.sha256
bash ../HEG2D-hierarchy/compile.sh
python analyze.py --plain
python analyze.py
python diagnostics.py
python pathscan.py
python transfer.py
python bridge.py
python repeat.py
python split.py
python coupling.py
python size.py
python stress.py
echo "All archived comparisons and compression checks reproduced."
