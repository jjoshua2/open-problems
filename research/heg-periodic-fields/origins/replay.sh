#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
if [ ! -f ../banks/cube54_90.npy ] || [ ! -f stiffness/tangent_native.so ]; then bash stiffness/replay.sh; fi
mkdir -p origins/data
source origins/items.sh
python origins/build.py
python origins/factorial.py $series
python origins/stationary.py $full
python origins/swap.py
python origins/beyond.py 26_90 74_90 74_60 26_60 74_50
python origins/implicit.py $source_tags
python origins/predict.py $forecast
python origins/local.py $matched
python origins/order_test.py $order
python origins/phonons.py
python origins/gaussian.py
g++ -std=c++17 -march=native -fPIC -shared -fopenmp -O3 -fno-math-errno origins/cubic.cpp -o origins/cubic.so
python origins/trial.py
python origins/cube_build.py
python origins/fluid.py 54_90 54_30
python origins/color.py
python origins/nodal.py 54_90 54_30
python origins/again.py 54_90 54_30
python origins/confirm54.py
python origins/restart.py
python origins/peaks.py
python origins/verify54.py
python origins/midpoint.py
python origins/spectator.py
python origins/residual.py
python origins/repeatstar.py
python origins/checkstar.py
python origins/summary.py
python origins/check.py
