#!/usr/bin/env bash
# Run inside research/heg-periodic-fields in a disposable checkout.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-7}
bash nodes/replay.sh
bash modes/build.sh fund big dress long mala fastmode
python modes/portable.py
OMP_NUM_THREADS=1 python modes/roundtrip.py
if [ "${1:-}" != "--full" ]; then exit 0; fi
# Generate the parent data (requires network access for pinned inputs).
bash nodes/replay.sh --full
python wave/common.py 74_10 74_20
python wave/energy.py 74_10 74_20
python modes/walk.py 14_30 14_80 14_70 14_40 26_30
python modes/study_modes.py 14_30 14_90 14_60 26_30 26_20 26_10 74_10 74_20
python modes/modefit.py 14_90 14_30 14_60 26_30 26_20 14_90+ 14_30+ 14_60+ 26_30+ 26_20+
python modes/rule.py 14_30 14_60 14_90 26_30 26_20 26_10 74_10 74_20
OMP_NUM_THREADS=1 python modes/verify.py 14_30 26_30
OMP_NUM_THREADS=1 python modes/confirm.py spin-14_30
python modes/confirm.py all-14_90 all-14_30 all-14_60 law-26_10 all-26_30 all-26_20
python modes/replicate.py 26_30 26_20
python modes/large_test.py 74_10
python modes/langevin.py 74_10 74_10+
bash modes/build.sh shift parent
python modes/gap.py
python modes/curvature.py 14_90 14_30 14_60
python modes/cycle.py 14_30
python modes/against.py 14_90 14_60 14_30 26_10 26_20+ 26_20 26_30
python modes/projector.py 100_128 60_128 30_128 -100_128 -60_128 -30_128
PYTHONPATH=modes python -c 'from projector import project;project(60,False,256,8,40000)'
python modes/summary_dmc.py
OMP_NUM_THREADS=1 python modes/sanity.py all-14_30 all-14_60 all-14_90 all-26_20 all-26_30 law-26_10 cycle-14_30
