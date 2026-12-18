#!/usr/bin/env bash
# Run in a disposable copy of this directory. Full runs regenerate results.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
python inputs.py
bash build.sh
python parity.py
python variants.py
if [ "${1:-}" != "--full" ]; then exit 0; fi
src="14_30 14_60 14_80 26_20 42_20 21_30 37_30"
dst="14_40 14_70 14_90 26_10 26_30 42_30 21_20 21_40 37_20"
python sampler.py 21000 $src
for seed in 31000 41000; do python sampler.py "$seed" $dst $src; done
# Keep the frozen weights in model/ by default. For a separate refit use
# python train.py $src, then compare with sources.json and rerun inputs.py.
export COMPACT=1
python validate.py
python direct.py
python between.py
python project.py
python bridge.py development
python bridge.py
python exponent.py
python recover.py
python wavelength.py
python combined.py
OMP_NUM_THREADS=1 python benchmark.py
python summarize.py
