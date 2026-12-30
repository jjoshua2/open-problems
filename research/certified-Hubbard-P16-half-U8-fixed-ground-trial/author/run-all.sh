#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
(cd /tmp/p16_u6_ground; sha256sum -c FROZEN.sha256) > control-input.log
(cd control; taskset -c 5,6 /tmp/p16_u6_ground/ground exact) > control.log 2>&1
grep -q 'EXACT N 48294646070757037877262834 H -509615633164238275332524896 H2 5377575253059856356111194240' control.log
bash run.sh
python exact_score.py > score.json
