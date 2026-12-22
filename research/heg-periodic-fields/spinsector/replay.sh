#!/usr/bin/env bash
# Run from research/heg-periodic-fields with the competition banks, or pass --parents.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-7} OMP_WAIT_POLICY=PASSIVE
if [ "${1:-}" = --parents ]; then bash competition/replay.sh --parents; fi
export PYTHONPATH=spinsector:competition:lowq:spinfit:spectra:joint:response:exchange:${PYTHONPATH:-}
mkdir -p spinsector/data
for name in weights spinwave singlet angle;do
  dest=$name
  flags=-fno-math-errno
  if [ "$name" = singlet ];then dest=su2;fi
  if [ "$name" = singlet ] || [ "$name" = angle ];then flags=-ffast-math;fi
  g++ -std=c++17 -O3 -march=native "$flags" -fPIC -shared -fopenmp spinsector/"$name".cpp -o spinsector/"$dest".so
done
python spinsector/bankprep.py mixS74 slopeS114 slopeB90 directslopeB90
python spinsector/crowding.py mixS74 slopeS114 slopeB90 directslopeB90
python spinsector/build_wide.py
python spinsector/fresh.py directslopeB90 mixS74 slopeS114
python spinsector/verify.py freshdirectslopeB90 freshmixS74 freshslopeS114
python spinsector/stripe.py
python spinsector/repeat.py
python spinsector/generate.py
python spinsector/pairs.py dressagp pureagp dressbase purebase
python spinsector/three.py
python spinsector/three.py stripe WCfm FM PM
python spinsector/helical.py
python spinsector/restore.py hexspiral0 hexstripe0 hexWCfm0
python spinsector/repair.py hexspiral0 hexstripe0 hexWCfm0 hexFM0 hexPM0
python spinsector/recheck.py
python spinsector/magnon.py
python spinsector/motion.py
python spinsector/singlet.py FM32 LFM0 LFM1
python spinsector/train.py
python spinsector/deep.py FM32 LFM0 LFM1
python spinsector/window.py LFM0 LFM1
python spinsector/sector_summary.py
python spinsector/peaks.py
python spinsector/brute.py
