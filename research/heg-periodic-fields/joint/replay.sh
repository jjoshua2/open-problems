#!/usr/bin/env bash
# Disposable checkout, cwd research/heg-periodic-fields. Reuses versioned JSON, no old trajectory banks.
set -eu
export PYTHONPATH=joint:response:exchange OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8} OMP_WAIT_POLICY=PASSIVE
mkdir -p ../banks joint/data
bash lattice/build.sh
python lattice/backflow_build.py
bash exchange/build.sh
python return/adapt.py
python return/native.py
python response/build.py
python response/fast.py
bash joint/build.sh
states='F32 C32 B90 F30 C30 S74 S114 X90'
python joint/start.py qF32 qC32 qB90 qF30 qC30 qS74 qS114 qX90
python joint/coupled.py $states
python joint/start.py fF31 fF33 fF32 fF30 fC32 fC31 fC30 fC33 fS74 fB90 fS114 fX90
python joint/assess.py $states
python joint/bridge2.py $states
python joint/repeat.py
python joint/phase.py
python joint/field.py
python joint/sizes.py
python joint/cells.py
python joint/anisotropy.py
python joint/gauss.py
python joint/transfer.py
python joint/direct.py S114 S74 B90
python joint/flow.py
python joint/export.py
python joint/reference_check.py
python joint/twists.py
python - <<'PY'
from twists import run
for i,t in enumerate(([1,0],[1,1],[0,1])):run(t,146100000+i*1000)
PY
python -c "from twists import run;run([1,1],147101000,(24,640,6000,7))"
python joint/summarize.py
python joint/forecast.py
