#!/bin/bash
# Run sequentially in research/heg-periodic-fields, with an outer nice -n 4.
set -euo pipefail
source grid/env.sh
mkdir -p guide31/data work/guide31
export HEG_REPLAY=1
for b in "$@"; do
    bash guide31/gas.sh "$b"
    bash guide31/crystal.sh "$b"
done
