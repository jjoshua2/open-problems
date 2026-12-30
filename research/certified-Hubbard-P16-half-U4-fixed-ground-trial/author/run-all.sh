#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
(cd /tmp/p16_u2_ground; sha256sum -c FROZEN.sha256) > control-input.log
(cd control; taskset -c 5,6 /tmp/p16_u2_ground/ground exact) > control.log 2>&1
grep -q 'EXACT N 533125056526617147069108330 H -9605618943936978192885856608 H2 173069928277727311206267904896' control.log
bash run.sh
python exact_score.py > score.json
