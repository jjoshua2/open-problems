#!/usr/bin/env bash
# Run from research/heg-periodic-fields. With --parents rebuild all earlier samples first.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8} OMP_WAIT_POLICY=PASSIVE
if [ "${1:-}" = --parents ];then bash spectra/replay.sh; fi
export PYTHONPATH=spinfit:spectra:joint:response:exchange
mkdir -p spinfit/data
for k in modes charge;do
  g++ -std=c++17 -march=native -O3 -fopenmp -fPIC -shared -fno-math-errno spinfit/$k.cpp -o spinfit/$k.so
done
python spinfit/build.py
python spinfit/commonfit.py S74 S114 B90
python spinfit/optimize.py S74 S114 B90
python spinfit/run.py S74 S114 B90
python spinfit/repeat.py
python spinfit/refine.py B90 S74 S114
python spinfit/profile_fit.py B90 S114 S74
python spinfit/raw3d.py
python spinfit/audit.py
python spinfit/best3d.py
python spinfit/profile_control.py
python spinfit/flowtest.py B90 S74 S114
python spinfit/check.py
python spinfit/leakage.py
python spinfit/stein.py S114/P30S114 S114/repeatS114 S74/P30S74 B90/U58B90
python spinfit/guide.py
python spinfit/nodecheck.py P30S114 repeatS114 guideS114 guide2S114
python spinfit/weighted.py guideS114 guide2S114
python spinfit/chargetwist.py
python spinfit/mixing.py
python spinfit/conditional.py
python spinfit/suscept.py
python spinfit/transfer64.py
