#!/usr/bin/env bash
# Start in research/heg-periodic-fields in a disposable checkout.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
if [ ! -f ../banks/block64_37.npy ] || [ ! -f lattice/backflow.so ] || [ ! -f shells/sampler.cpp ] || [ ! -f return/native.cpp ]; then bash lattice/replay.sh; fi
mkdir -p exchange/data
bash exchange/build.sh
python exchange/native.py
python exchange/starnative.py
python exchange/common.py 2_30_pair 2_30_along 2_30_square 2_30_row 3_90_pair 2_37_pair 2_25_pair 3_60_pair 3_120_pair 2_20_pair 2_40_pair 2_27_pair 2_34_pair 3_75_pair 3_100_pair 3_140_pair
python exchange/bridge.py 2_30_crystal_pair 2_30_crystal_along 2_30_crystal_square 2_30_crystal_row 3_90_crystal_pair 2_30_crystal_half 2_30_crystal_zigzag 2_30_crystal_block 2_30_zigzag_half 2_30_zigzag_block 2_30_half_block 2_37_crystal_pair 2_25_crystal_pair 3_60_crystal_pair 3_120_crystal_pair 2_20_crystal_pair 2_40_crystal_pair 2_27_crystal_pair 2_34_crystal_pair 3_75_crystal_pair 3_100_crystal_pair 3_140_crystal_pair 2_37_crystal_half 2_37_crystal_zigzag 2_37_crystal_block 2_37_zigzag_half 2_37_zigzag_block 2_37_half_block
banks='crystal64_30 bf64_30 crystal54_90 follow90 bare74_30 star74 crystal64_37 bf64_37 crystal54_60 follow60 bare114_30 crystal64_27 bf64_27 fixed64_40 crystal54_120 follow120 compact74 direct74'
python exchange/verify.py
python exchange/measure.py $banks
python exchange/reconstruct.py star74 compact74 direct74
python exchange/screen.py $banks
python exchange/compress.py $banks
python exchange/quartic.py $banks
python exchange/predict.py $banks bf64_25 follow75 bf64_34 follow100 bare26_30 bare58_34 bare90_34 bare98_34 bare114_34 bare74_34 bare114_40 bare74_40 bare74_20 bf64_20 follow140 freshfixed64_40 crystal64_25 crystal64_34 crystal54_75 crystal54_100
python exchange/affine.py bf64_30 bf64_37 crystal64_30 follow60 follow90 follow120 crystal54_90 bare74_30 bare114_30 star74 compact74 direct74 fixed64_40 bf64_27
python exchange/directrun.py crystal64_30 bf64_30 follow90 crystal54_90 bare74_30 bare114_30 bf64_37 crystal64_37
PYTHONPATH=exchange python - <<'PY'
from directrun import *
for i,tag in enumerate(['crystal54_60','follow60']):run(tag,compact(tag),'dip'+tag,77000900+i*100)
PY
python exchange/starrun.py
python exchange/frozen.py bf64_34 follow75 bare114_34 bare74_30 follow100
python exchange/interpolate.py 32 34 rep32
python exchange/confirm_run.py
python exchange/texturetest.py dipbf64_30 frozenbf64_34 dipbf64_37 dipcrystal64_30 dipcrystal64_37
python exchange/phase.py
python exchange/focus.py
python exchange/bracket.py
python exchange/audit.py
python exchange/hold34.py
python exchange/six.py
python exchange/scale.py dipbare114_30 dipbare74_30 dipbf64_30 dipfollow90 dipcrystal64_30 dipcrystal54_90 dipbf64_37 dipcrystal64_37
python exchange/refine.py bare114_30 bare74_30
python exchange/repeat114.py
python exchange/stress.py
python exchange/balance.py dipbare74_30 checkbare74_30 dipbare114_30 softbare114_30
python exchange/package.py
python exchange/summary.py
python exchange/check.py
