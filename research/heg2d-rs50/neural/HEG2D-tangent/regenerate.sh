#!/bin/bash
# Rewrites results. Use a disposable checkout.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash ../HEG2D-hierarchy/compile.sh
mkdir -p cache
python transfer.py
python kernel35.py
python extend.py setup
if [[ "${1:-}" == --sample ]]; then
    for k in 21_P_21_0_25 26_P_13_13_25 21_P_21_0_30 26_P_13_13_30; do python direct.py "$k"; done
    for k in 21_P_21_0_23 26_P_13_13_23 21_P_21_0_35 26_P_13_13_35; do python sample_more.py "$k"; done
    for k in 21_P_21_0_30 26_P_13_13_30 37_P_37_0_30 42_P_21_21_30; do python extend.py "${k}_close"; done
    python follow42.py 42_P_21_21_30_close
fi
python forecast_new.py
python forecast_new.py --direct
python near.py
python near.py --direct
python bridge.py --failed
python bridge.py
python bridge.py --direct
python audit.py
python matched.py
python extend.py report
python extend.py stress
python follow42.py report
python tangent.py
for k in 21_P_21_0_15 26_P_13_13_15; do python nodes.py "$k"; done
python arms.py
python shell_control.py
python carrier.py
python degree.py
python path_derivative.py
python overlap.py
python pressure.py
python guards.py
python verify_state.py
python true_cusp.py
python smooth_check.py
python derivative_check.py
