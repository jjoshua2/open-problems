#!/usr/bin/env bash
# Run in research/heg-periodic-fields, disposable checkout.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
if [[ ! -f ../banks/walk14_30-2.npz ]]; then bash cycles/replay.sh --full; else bash cycles/replay.sh; fi
mkdir -p melt/data
echo "106548bb6dfedff70fe19e678df438927d0600d8d57d15eb87172f8d64be7015  melt/pr78.npz" | sha256sum -c -
python melt/build.py
g++ -I. -std=c++17 -march=native -O3 -fopenmp -fPIC -shared -fno-math-errno melt/local.cpp -o melt/local.so
python melt/controls.py
python melt/solve.py 14_30 14_60 14_90 26_30
python melt/checkstep.py 14_30 14_60 14_90 26_30
python melt/distinct.py 14_30-2 14_60-1 14_90-1 26_30-1
python melt/transfer.py
items='26_20 26_30 42_20 42_30 74_20 74_30'
python melt/draw.py $items
python melt/bonds.py $items
python melt/hold.py freeze
PYTHONPATH=melt python -c "import draw; draw.sample('74_30',True)"
python melt/hold.py
python melt/correction.py
python melt/tied.py $items
python melt/direct74.py
python melt/order.py
