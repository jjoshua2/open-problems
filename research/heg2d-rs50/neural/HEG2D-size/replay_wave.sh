#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
sha256sum -c --quiet *.sha256 SHA256SUMS FILTERSUMS MODESUMS WAVESUMS
bash compile.sh
python replay_wave.py "$@"
