#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
sha256sum -c --quiet *.sha256 SHA256SUMS FILTERSUMS MODESUMS WAVESUMS EIGHTSUMS SPINSUMS
bash compile.sh
for step in 26 50 14 modes; do
    python replay_spin.py "$step"
done
echo "Verified the spin locks, density test, derivative matrices, finite changes and control failures."
