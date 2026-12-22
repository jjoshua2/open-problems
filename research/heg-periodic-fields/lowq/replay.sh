#!/usr/bin/env bash
# Run in research/heg-periodic-fields. Use --parents when the previous builds and banks are missing.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-7} OMP_WAIT_POLICY=PASSIVE
if [ "${1:-}" = --parents ];then bash spinfit/replay.sh --parents;fi
export PYTHONPATH=lowq:spinfit:spectra:joint:response:exchange
mkdir -p lowq/data
python lowq/forecast128.py
python lowq/prospect.py
python lowq/observe128.py
python lowq/dens128.py
python lowq/swaps.py
python lowq/exchange_cov.py
g++ -std=c++17 -march=native -O3 -fopenmp -fPIC -shared -fno-math-errno lowq/bonds.cpp -o lowq/bonds.so
python lowq/order.py fF{30,31,32,33} tri128_{0,1} dens128_{32,30,33,31}_{0,1} sw128_{0,1}
python lowq/window.py
python lowq/search.py
python lowq/bridge.py
python lowq/pool.py
python lowq/confirm.py
python lowq/guide_transfer.py
python lowq/guide_control.py
python lowq/kernels.py
python lowq/coeff.py B90 S74 S114
python lowq/accuracy.py
python lowq/fixed_runs.py
python lowq/mixed.py
python lowq/diagnose.py
python lowq/station.py
python lowq/repair.py
python lowq/paired_low.py dirP05B90/B90/1 dirP15B90/B90/1 pilotB90/B90/2 pilotS74/S74/1 guideS114/S114/2 guide2S114/S114/2 mixS74/S74/1 mixS114/S114/1 mixB90/B90/1 slopeB90/B90/1 slopeS114/S114/1
python lowq/verify.py
