#!/bin/bash
# Overwrites outputs. Use only in a disposable worktree.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash compile.sh
if [[ "$1" == "--sample" ]]; then
    python wave_forecast.py setup
    for name in test45p test50b test10p; do
        python wave_forecast.py "$name"
    done
fi
for name in test45p test50b test10p; do
    python wave_bank.py "$name"
done
python wave_score.py
python wave_check.py
python wave_wide.py
python wave_wide.py --checks
python spin_edge.py
python exchange_test.py
python gaussian_moments.py
python wave_mesh.py
python wave_flow.py
python wave_volume.py
python wave_block.py
python stress_volume.py
python wave_pairing.py
python wave_contact.py
python wave_noise.py
