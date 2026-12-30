#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
(cd /tmp/pa16_u4_ground; sha256sum -c FROZEN.sha256) > control-input.log
(cd control; taskset -c 5,6 /tmp/pa16_u4_ground/ground exact) > control.log 2>&1
grep -q 'EXACT N 323754347499979959361187178 H -4724708720895924912876837504 H2 68950031620228323589428859456' control.log
bash run.sh
python exact_score.py > score.json
