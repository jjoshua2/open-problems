#!/usr/bin/env bash
# Run from research/heg-periodic-fields in a disposable checkout.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-7}
bash replay.sh
python return/restore.py
bash return/build.sh
mkdir -p return/{checks,screen,pre,controls}
python return/smoke.py
if [ "${1:-}" != "--full" ]; then exit 0; fi
small="21_20 21_30 21_40 26_10 26_20 26_30 37_20 37_30 42_20 42_30"
big="37_10 57_10 74_10 74_20 113_10 114_10"
fit="$small 14_30 14_60 14_80"
for seed in 31000 41000; do python sampler.py "$seed" $fit; done
python validate.py $fit
python return/largecell.py $big
python return/study.py $fit $big
python return/reverse.py $small
python return/confirm.py
python return/controls.py fit $small $big
python return/holdout.py $big
bash return/run_controls.sh $small $big
python return/targets.py 21_20 21_30 21_40 26_10 $big
python return/contraction.py
python return/back3.py
python return/direct3.py
python return/geometry.py
python return/shells.py $big
python return/joint.py $big
python return/transfer.py
python return/slope.py $big
python return/package.py
python return/audit.py
python return/probes.py
OMP_NUM_THREADS=1 python return/timing.py
python return/archive.py
python return/tables.py
