#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
sha256sum -c --quiet *.sha256 SHA256SUMS FILTERSUMS MODESUMS
bash compile.sh
python -c 'import contact25; contact25.prepare()'
python replay_modes.py
