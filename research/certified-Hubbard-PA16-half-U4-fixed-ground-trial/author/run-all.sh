#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
(cd /tmp/pa16_ground; sha256sum -c FROZEN.sha256) > control-input.log
(cd control; taskset -c 5,6 /tmp/pa16_ground/ground exact) > control.log 2>&1
grep -q 'EXACT N 4058705874306100626306622884 H -81631580046519873966146575104 H2 1641832413399664766812571420608' control.log
bash run.sh
python exact_score.py > score.json
