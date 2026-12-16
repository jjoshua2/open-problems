#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
sha256sum -c --quiet locked.sha256 second.sha256 third.sha256 fourth.sha256 fifth.sha256 SHA256SUMS
bash ../HEG2D-hierarchy/compile.sh
python replay.py
