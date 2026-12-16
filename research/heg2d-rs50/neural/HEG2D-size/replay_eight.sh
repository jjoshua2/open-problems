#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
bash replay_wave.sh "$@"
sha256sum -c --quiet EIGHTSUMS
source env.sh
python replay_eight.py
