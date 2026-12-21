#!/usr/bin/env bash
# From research/heg-periodic-fields in a disposable checkout
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
if [ ! -f ../banks/direct74.npy ]; then bash melt/replay.sh; fi
mkdir -p order/data
python order/build.py
python order/spec.py
sed '/#include "melt\/local.h"/a #include "order/compact.h"' melt/local.cpp >order/compact.cpp
for name in spatial spectrum ring quad four compact shell; do
  case "$name" in
    compact|quad) lib=$name;;
    spectrum) lib=libspec;;
    *) lib=lib$name;;
  esac
  g++ -I. -std=c++17 -march=native -O3 -fopenmp -fPIC -shared -fno-math-errno order/$name.cpp -o order/$lib.so
done
python order/tests.py
python order/screen.py 14_30-2 14_60-1 14_90-1 26_30
python order/fresh.py
python order/repeat26.py
python order/newnode.py
items='direct74 panel26_30 panel42_30 hold74_30 panel26_20 panel42_20 panel74_20'
python order/four.py $items
python order/compact.py
python order/package2.py
python order/shell_fit.py $items fresh26 14_30-2 14_60-1 14_90-1 checkQ
python order/package3.py
python order/joint.py checkQ qdraw
python order/nodescan.py
for name in spatial ring cage; do python order/$name.py $items panel74_30 fresh26 compact74 big114_10 big74_20; done
for name in exchange paired; do python order/$name.py $items fresh26 compact74; done
python order/spectrum.py $items fresh26 compact74 big114_10
