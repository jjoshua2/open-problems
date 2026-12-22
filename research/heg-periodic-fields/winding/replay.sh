#!/usr/bin/env bash
# Run in research/heg-periodic-fields. Regenerate earlier banks with --parents.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-7} OMP_WAIT_POLICY=PASSIVE
if [ "${1:-}" = --parents ];then bash spinsector/replay.sh --parents;fi
export PYTHONPATH=winding:spinsector:competition:lowq:spinfit:spectra:joint:response:exchange:${PYTHONPATH:-}
mkdir -p winding/data
g++ -O3 -std=c++17 -march=native -fopenmp -fPIC -shared winding/cubic.cpp -o winding/cubic.so
python winding/bridge_wc.py WCfm32 LWCfm0 LWCfm1
python winding/double.py WCfm32 LWCfm0 LWCfm1
python winding/lock.py
python winding/lock.py LWCfm0 LWCfm1 WCfm32
python winding/jointlock.py
python winding/jointlock.py LWCfm0 LWCfm1 WCfm32
python winding/contrast.py LFM0 LFM1 LWCfm0 LWCfm1
python winding/summary.py
python winding/positions.py
python winding/skew.py
python winding/bcc.py
python winding/project3.py
python winding/bccspin.py
python winding/orderprobe.py bcc54 hexWCfm0 WCfm32 LWCfm0 LWCfm1
python winding/collinear.py
python winding/axis.py
python winding/matching.py
python winding/chiral.py hexspiral1 hexspiral0 hexstripe0
python winding/ablate.py directslopeB90 mixS74 slopeS114
python winding/fresh_r.py mixS74 slopeS114
python winding/export_r.py
python winding/verify_r.py
python winding/bridge_r.py
python winding/repeat_r.py
