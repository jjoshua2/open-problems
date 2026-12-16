#!/bin/bash
# Run in a disposable copy. Rebuilds npz archives, which may change file hashes.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
bash compile.sh
bash star_compile.sh
g++ -shared -fPIC -O3 cell_radial.cpp -o cell_radial.so
for group in first second third; do
    if [[ "$group" == second ]]; then
        python star_density.py
    elif [[ "$group" == third ]]; then
        python star_stein.py
        python star_gauss.py train
        python star_new.py
    fi
    if [[ "${1:-}" == --sample ]]; then python star13.py "$group"; fi
    python star_energy.py "$group"
    python star_bank.py "$group"
    python star_score.py "$group"
    if [[ "$group" != third ]]; then python star_charge.py "$group"; fi
done
for group in first second third; do python star_gauss.py "$group"; done
python star_return.py
python star_verify.py
python star_summary.py
python replay_star.py
