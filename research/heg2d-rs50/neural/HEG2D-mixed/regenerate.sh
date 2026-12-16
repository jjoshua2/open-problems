#!/bin/bash
# This regenerates files. Use a disposable checkout.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash ../HEG2D-hierarchy/compile.sh
export NUMBA_NUM_THREADS=3
python imbalance.py
if [[ "${1:-}" == --sample ]]; then
    for k in 21_P_21_0_40 42_P_21_21_5 42_P_21_21_1 21_P_21_0_15 26_P_13_13_15 26_P_21_5_15; do
        python fresh.py "$k"
    done
    for k in 42_P_21_21_1 21_P_21_0_40; do python fresh.py "$k" --repeat; done
    bash rerun.sh
fi
python geometry.py
python -c 'from geometry import run,targets; run(targets[0],steps=16); run(targets[-1],steps=16)'
python data.py
python safety.py
python early.py
python cubic.py
python decision.py
python approximation.py
python split_terms.py
python slope.py
python convention.py
python local.py
python confirm.py --hessian
python plain40.py --hessian
python verify_local.py
python cusp.py
python radial_fix.py
python radial_check.py
python compact_replay.py --pack
