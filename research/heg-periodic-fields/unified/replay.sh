#!/usr/bin/env bash
# Run from research/heg-periodic-fields in a disposable checkout.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-7}
bash wave/replay.sh
bash unified/build.sh
python unified/verify_pr.py
python unified/smoke.py
if [ "${1:-}" != "--full" ]; then exit 0; fi
mkdir -p ../banks unified/data
items="14_90 14_30 14_60 14_40 14_70 14_80 74_10 74_20 114_10"
radii="90 30 60 40 70 80"
python wave/common.py $items
python wave/energy.py $items
python unified/bank.py $radii
python unified/fit.py $radii
python unified/direct.py $radii
python unified/projection.py $radii
python unified/spin.py $radii
python unified/confirm_spin.py $radii
python unified/repeat.py
python unified/transfer.py 40 70 80
python unified/square.py 74_10 74_20 114_10
python unified/bands.py 74_10 74_20 114_10
python unified/check2.py 74_20 74_10
python unified/export2.py
python unified/probe2.py
OMP_NUM_THREADS=1 python unified/timing.py
python unified/smoke.py
