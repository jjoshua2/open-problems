#!/usr/bin/env bash
# HEG=<disposable checkout of heg-periodic-fields>/research/heg-periodic-fields bash setup.sh
set -eu
here=$(cd "$(dirname "$0")" && pwd)
cd "$HEG"
python inputs.py
bash build.sh
python return/restore.py
bash return/build.sh
bash wave/build.sh
g++ -I. -std=c++17 -march=native -fopenmp -fno-math-errno -O3 -shared -fPIC "$here/walk.cpp" -o gapwalk.so
g++ -I. -std=c++17 -march=native -fopenmp -fno-math-errno -O3 -shared -fPIC "$here/transport.cpp" -o transport.so
