#!/usr/bin/env bash
# Run from research/heg-periodic-fields in a disposable checkout.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
if [ ! -f ../banks/compact74.npy ] || [ ! -f order/compact.so ]; then bash order/replay.sh; fi
mkdir -p shells/data
python shells/build.py
python shells/tests.py
python shells/harmonic.py
items='direct74 qdraw compact74 14_30-2 fresh26 panel26_20 panel42_20 panel74_20 panel26_30 panel42_30 14_60-1 14_90-1 hold74_30 checkQ'
python shells/prep.py compact74 direct74 panel26_30 panel42_30 panel74_20 panel26_20 panel42_20 hold74_30
python shells/three.py qdraw checkQ
python shells/features.py $items tcsQ
python shells/solve.py $items
python shells/response.py $items
python shells/images.py qdraw 14_60-1 14_90-1
python shells/confirm.py
python shells/node.py qdraw fresh26
python shells/nodefit.py qdraw fresh26
python shells/drawnew.py
python shells/package.py
python shells/prep.py star74
python shells/features.py star74
python shells/exterior.py star74 compact74 direct74 hold74_30 fresh26 panel42_30 panel26_30 panel26_20 panel42_20 panel74_20
python shells/distance.py star74 compact74 panel74_20 panel42_30 panel42_20 fresh26 panel26_20 direct74 hold74_30
python shells/change.py
python shells/tilt.py star74 panel26_20 panel42_20 panel74_20 fresh26 panel42_30 direct74
python shells/check.py
