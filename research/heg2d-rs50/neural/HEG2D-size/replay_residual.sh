#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
sha256sum -c --quiet *.sha256 SHA256SUMS FILTERSUMS MODESUMS WAVESUMS EIGHTSUMS SPINSUMS REFINESUMS ARCSUMS CELLSUMS STARSUMS RESIDUALSUMS
bash compile.sh
python replay_residual.py "$@"
