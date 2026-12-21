#!/usr/bin/env bash
# Run from the parent research directory in a disposable checkout.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
if [ ! -f ../banks/star74.npy ] || [ ! -f shells/moments.so ]; then bash shells/replay.sh; fi
mkdir -p stiffness/data
bash stiffness/build.sh
source stiffness/items.sh
python stiffness/sweep.py $systems
python stiffness/rings.py $old $matched
python stiffness/metrics.py $old $matched
python stiffness/project.py $extended
python stiffness/analyze.py $matched $old
python stiffness/reduce.py $extended
bash stiffness/repeat.sh
rep="rep114_34 rep114_37 rep114_40"
python stiffness/transport.py $matched $rep
python stiffness/crystal.py
python stiffness/cube.py 14_30 54_30 38_30 66_30 54_90 14_90 38_90 66_90
python stiffness/gates.py
python stiffness/noise.py
python stiffness/sweep.py $testset
extra=""
for t in $testset; do extra="$extra bare$t"; done
python stiffness/bands.py $matched $rep star74 compact74 direct74 panel74_20 fresh26 $extra
python stiffness/derivative.py $matched $rep $extra
python stiffness/tangent.py $matched $rep $extra
python stiffness/validate.py 74_30 114_30 90_34 114_40
python stiffness/probe.py
python stiffness/other.py
python stiffness/fit.py $matched $rep $extra star74 compact74 direct74 panel42_30 panel26_30 fresh26
python stiffness/check.py
