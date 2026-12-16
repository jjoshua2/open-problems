#!/bin/bash
# Rebuild in a disposable checkout, using the original predictions and seeds.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash compile.sh
g++ -O3 -fPIC -shared cell_radial.cpp -o cell_radial.so
if [[ ${1:-} == --sample ]]; then
    python cell26.py 1 42 1790100 tri42
    python cell26.py 1 42 1790200 trishort42
    python cell26.py 1 30 1790300 trishort30
    python cell_hold.py sample
fi
for n in tri42 trishort42 trishort30; do python cell_eval.py "$n"; done
for n in tri42 metric; do python cell_bank.py "$n"; done
for n in trishort42 trishort30; do python cell_bank.py "$n" 4 8; done
for n in balance dense fresh far; do python cell_bank.py "$n" 16 24; done
python cell_bank.py hold 16
python cell_check.py tri42 metric trishort42 trishort30 balance dense fresh far hold
python cell_score.py tri42 metric trishort42 trishort30
python cell_state.py
python cell_learn.py
python cell_joint.py
python cell_cross.py tri42 metric balance dense fresh far
python cell_transfer.py
python cell_scale.py metric balance dense fresh far
python cell_center.py metric balance dense fresh far
python - <<'PY'
from cell_hold import plan
from replay_cell import read
from replay_modes import same
same(plan(),read('hold_lock'))
PY
python cell_hold_score.py
python -c "from replay_cell import *; save(root/'summary.json',conclusions())"
python replay_cell.py
