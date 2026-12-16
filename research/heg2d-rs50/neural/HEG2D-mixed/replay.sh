#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
sha256sum -c --quiet locked.sha256 second.sha256 confirm.sha256 plain40.sha256 radial.sha256 SHA256SUMS
python compact_replay.py
