#!/bin/bash
# Use a disposable checkout. Rebuilding overwrites the archived numerical files.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash compile.sh
if [[ "${1:-}" == --sample ]]; then
    python predict25.py setup
    python challenge.py setup
    python predict25.py test29
    python predict25.py test37
    python challenge.py sample
fi
python predict25.py bank
python mode_bank.py 18 26 29 37 blind 42 21 29s 29x 37s 37x 42x 58 18new 26new 37pol
python projected.py
python mode_checks.py
python state25.py
python contact25.py
python corner_change.py --make
python corner_change.py --slopes
python corner_change.py
python challenge.py bank
python challenge.py report
python challenge.py check
python opposite_checks.py
python exponent.py
python compare_modes.py
python replay_modes.py
