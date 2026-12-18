#!/usr/bin/env bash
# Run from research/heg-periodic-fields in a disposable checkout.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-7}
bash return/replay.sh
mkdir -p wave/data
bash wave/build.sh
python wave/verify65.py
python wave/smoke.py
if [ "${1:-}" != "--full" ]; then exit 0; fi
items="14_90 74_10 113_10 114_10 57_10 37_10 74_20 14_30 14_40 14_60 14_70 14_80"
python wave/common.py $items
python wave/check.py $items
python wave/walk.py
python wave/long.py
python wave/energy.py 351000 361000 371000 381000 441000 14_90 74_10 113_10 114_10 57_10 37_10 74_20
python wave/cells.py
python wave/predict.py
python wave/test_portable.py
python wave/back2.py 74_10
python wave/stein.py 113_10 74_10
python wave/refresh.py 113_10 114_10
# Refit generates alternative weights in the disposable checkout only.
python wave/cubic.py 90 test
python wave/compare65.py
python wave/newwalk.py
python wave/newwalk.py --long
python wave/precision.py
python wave/test3.py
python wave/export.py
python wave/stress.py
OMP_NUM_THREADS=1 python wave/timing.py
