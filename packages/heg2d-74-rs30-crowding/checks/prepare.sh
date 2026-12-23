#!/usr/bin/env bash
# Fetch the pinned states and build the reference C++ sampler. Run from this folder inside the repository.
#   bash prepare.sh WORKDIR     (needs g++, and python with jax, numpy and scipy)
set -euo pipefail
here=$PWD
work=$(mkdir -p "$1" && cd "$1" && pwd)
git fetch -q origin 3deb470dd3780d0a47a9165a0cb1878d13658bfc 00423fe7e3a3f188ba41baf820b65eace1799675
git show 00423fe:research/heg2d-crowd30/submission-crowd30/state.py > "$work/pinned_crowding.py"
git show b32df4c:research/heg2d-ext30/submission-ext30/state.py > "$work/pinned_pr95.py"
[ -d "$work/ref" ] || git worktree add -q --detach "$work/ref" 3deb470
cd "$work/ref/research/heg-periodic-fields"
mkdir -p ../banks
export PYTHONPATH=spinsector:competition:lowq:spinfit:spectra:joint:response:exchange:. OPENBLAS_NUM_THREADS=1
bash build.sh
for f in lattice/*.cpp joint/*.cpp response/*.cpp exchange/*.cpp spectra/*.cpp spinfit/*.cpp competition/*.cpp spinsector/weights.cpp; do
  g++ -std=c++17 -O3 -march=native -fno-math-errno -fopenmp -fPIC -shared -I. -Ilattice "$f" -o "${f%.cpp}.so" 2>/dev/null ||
    echo "not built, and not needed if the last step succeeds: $f"
done
python lattice/backflow_build.py
python return/adapt.py
python return/native.py
python response/build.py
python response/fast.py
python spectra/native.py
python spinfit/build.py
python spinsector/build_wide.py
python "$here/build_plain.py" all
python "$here/build_plain.py" one
ls "$PWD"/spinsector/{widesquare,plain_all,plain_one}.so
