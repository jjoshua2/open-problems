#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
(cd /tmp/pa16_u6_ground; sha256sum -c FROZEN.sha256) > control-input.log
(cd control; taskset -c 5,6 /tmp/pa16_u6_ground/ground exact) > control.log 2>&1
grep -q 'EXACT N 62431395513830514128919516 H -681274367659579678163604320 H2 7434316664075524699096922688' control.log
bash run.sh
python exact_score.py > score.json
