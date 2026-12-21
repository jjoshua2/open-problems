#!/usr/bin/env bash
# Run from research/heg-periodic-fields. Existing native builds must match this machine.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
if [ ! -f origins/initial3.so ] || [ ! -f origins/data/again54_90.json ]; then bash origins/replay.sh; fi
mkdir -p ../banks lattice/data
bash lattice/build.sh
python lattice/neighbor_build.py
python lattice/backflow_build.py
python lattice/filters.py
python lattice/matched.py
python lattice/continue54.py 120 140 90 100 60 75
python lattice/solve.py crystal_3_90 fluid_2_30 crystal_3_120 crystal_2_30 crystal_3_140 crystal_2_37 fluid_2_37 crystal_3_100 crystal_2_34 fluid_2_34 crystal_2_40 fluid_2_40 crystal_3_60 crystal_3_75
python lattice/verify.py
python lattice/translate.py original_3_90 original_3_120 original_2_30 repeat_3_90 original_3_140 original_2_37 original_3_75 original_3_60 original_3_100 original_2_34 original_2_40
python lattice/window.py 81 84 60 140 rep81 rep84 82.5
python lattice/hop.py 2_30 3_90 2_37 3_120
python lattice/zigzag.py 30 37 half30 half37 block30 block37
python lattice/bf2.py 30 37 34 40
python lattice/lower.py 25 20 27
python lattice/confirm.py 34 27
python lattice/stability.py 40 34 30 rep40 fresh40
python lattice/texture.py block64_30 block64_37 fluid64_30 crystal64_30 fluid64_37 crystal64_37 fluid64_34 crystal64_34 fluid64_40 crystal64_40 zigzag64_30 zigzag64_37 half64_30 half64_37 bf64_25 bf64_30 bf64_34 bf64_37 crystal64_25 bf64_40 crystal64_20 bf64_20 crystal64_27 bf64_27
python lattice/connected.py freshfixed64_40 fixed64_40 bf64_37 fixed64_34 fixed64_30 bf64_34 repbf64_34 bf64_40 crystal64_30 half64_30 zigzag64_30
python lattice/mirror.py bf64_30 bf64_37 bf64_27 bf64_25 bf64_20 bf64_34 repbf64_34 bf64_40 fixed64_40 freshfixed64_40 fixed64_34 fixed64_30
python lattice/portable.py
python lattice/summary.py
python lattice/check.py
