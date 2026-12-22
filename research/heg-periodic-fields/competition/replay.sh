#!/usr/bin/env bash
# From research/heg-periodic-fields. Pass --parents to reproduce the earlier banks first.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-7} OMP_WAIT_POLICY=PASSIVE
if [ "${1:-}" = --parents ];then bash lowq/replay.sh --parents;fi
export PYTHONPATH=competition:lowq:spinfit:spectra:joint:response:exchange:${PYTHONPATH:-}
mkdir -p competition/data
python competition/tri_build.py
python competition/compete.py 32
python competition/largecell.py
python competition/largecell.py PM0 FM0 PM1 FM1 WCfm0 WCfm1
for src in other trends; do
  g++ -std=c++17 -march=native -O3 -fopenmp -fPIC -shared -fno-math-errno competition/$src.cpp -o competition/$src.so
done
python competition/transport.py {PM,FM,half,quarter,split,nematic,stripe,WCfm}32 L{PM,FM,WCfm}{0,1}
python competition/momentum.py WCfm32 stripe32 LWCfm0 LWCfm1
python competition/compare_cells.py
python competition/structure.py
python competition/curvature.py
python competition/tilt.py base swap
python competition/flow_build.py
python competition/screen.py slopeB90 mixS74 slopeS114
python competition/localfit.py slopeB90 mixS74 slopeS114
python competition/localfit.py --project slopeB90 mixS74 slopeS114
python competition/coefficient.py
python competition/validate.py slopeB90 mixS74 slopeS114
python competition/splits.py
python competition/adcheck.py mixS74 slopeS114 mixB90 slopeB90 mixS114 directslopeB90 directmixS74 directslopeS114
