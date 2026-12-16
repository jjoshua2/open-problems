#!/bin/bash
# Use in a disposable full checkout with the three wave trials present.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash compile.sh
python wave_exponent.py
python wave_width.py
if [[ "$1" == "--sample" ]]; then
    python wave_eight.py setup
    python wave_eight.py sample
fi
python wave_eight.py bank
python wave_eight.py report
python wave_eight.py check
