#!/usr/bin/env bash
# Run from research/heg-periodic-fields in a disposable checkout.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-7}
bash unified/replay.sh
bash nodes/build.sh --cascade
OMP_NUM_THREADS=1 python nodes/smoke.py
if [ "${1:-}" != "--full" ]; then exit 0; fi
mkdir -p ../banks
fit="14_90 26_30 14_30 14_60 26_20 26_10"
square="26_30 26_20 26_10"
python sampler.py 31000 $square
python nodes/base.py $square
python unified/confirm_spin.py 90 80 70 60 40 30
CASCADE=1 python nodes/learn.py $fit
python nodes/freeze.py $fit
python nodes/transport.py 14_30 26_30 14_40 14_70 14_80
OMP_NUM_THREADS=1 python nodes/export.py $fit 14_40 14_70 14_80
python nodes/checknode.py $fit
python nodes/stable.py $fit 26_30+
OMP_NUM_THREADS=1 python nodes/near.py
python nodes/archive.py $square
python nodes/ablate.py $fit
python nodes/relax.py 26_30 14_90 14_30
python nodes/response.py 26_30 14_90
python nodes/compare.py
OMP_NUM_THREADS=1 python nodes/pr_parity.py
OMP_NUM_THREADS=1 python nodes/smoke.py --save
OMP_NUM_THREADS=1 python nodes/timing.py
