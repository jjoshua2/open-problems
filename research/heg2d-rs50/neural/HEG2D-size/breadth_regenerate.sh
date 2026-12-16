#!/bin/bash
# Use only in a disposable checkout. Old HEG2D-size rows are inputs.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash compile.sh
if [[ "${1:-}" == --sample ]]; then
    python breadth.py setup
    python breadth.py 18_P_9_9_30
    python breadth.py 58_P_29_29_30
    python crossed.py setup
    python crossed.py 18new
    python crossed.py 26new
    python blind35.py setup
    python blind35.py draw
fi
python breadth.py report
python breadth.py check
python plasma.py 26 21 37x 42x
python action.py 18 29 37 42 29s 29x 37s 58
python check_action.py
python crossed.py report
python crossed.py score
python crossed.py check
python action_state.py
python normalize_filter.py
python blind35.py report
python blind35.py check
python action_split.py
python breadth_replay.py --write
python breadth_replay.py
