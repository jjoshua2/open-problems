#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
(cd /tmp/p16_u4_ground; sha256sum -c FROZEN.sha256) > control-input.log
(cd control; taskset -c 5,6 /tmp/p16_u4_ground/ground exact) > control.log 2>&1
grep -q 'EXACT N 123086898531579457517208878 H -1676671862184352213292059520 H2 22839380689403658431061701248' control.log
bash run.sh
python exact_score.py > score.json
