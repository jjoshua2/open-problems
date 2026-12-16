#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=4
mkdir -p .first
bash compile.sh
g++ -shared -fPIC -O3 cell_radial.cpp -o cell_radial.so
python first_obs.py
python first_modes.py
python first_edge.py
if [[ ${1:-} == --train ]]; then
    python first_train.py prior add plasma plus warm
    python -c 'from first_balance import train_balanced; train_balanced()'
    python first_repeat.py train
    shift
    set -- --sample
fi
if [[ ${1:-} == --sample ]]; then
    python first_bridge.py run
    python first_repeat.py draw
else
    python first_repeat.py evaluate
fi
python first_score.py early late transfer
python first_map.py early late transfer
python first_long.py "$@"
python first_combo.py "$@"
python first_follow.py
python first_state.py
python first_summary.py
python replay_first.py
