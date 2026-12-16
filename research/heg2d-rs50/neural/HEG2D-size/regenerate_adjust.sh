#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=3
bash compile.sh
g++ -shared -fPIC -O3 cell_radial.cpp -o cell_radial.so
mkdir -p .adjust
old=(fresh balance far metric tri42 dense)
testsets=(new50 new50b new46 newtri)
python adjust_features.py "${old[@]}"
python - <<'PY'
import adjust_plan as a
from replay_residual import same
for key in a.training:a.save_metric(key)
a.source()
same(a.train(),a.read('plan'))
PY
if [[ ${1:-} == --sample ]]; then
    python adjust_draw.py "${testsets[@]}"
else
    python - <<'PY'
import adjust_draw as d
for key in d.draws:
    d.baseline(key)
    d.build(key)
    d.jax.clear_caches()
PY
fi
python adjust_state.py
python adjust_score.py "${old[@]}" "${testsets[@]}" summary
python adjust_force.py "${old[@]}" "${testsets[@]}"
python adjust_ablate.py "${testsets[@]}"
python adjust_audit.py
python adjust_stress.py "$@"
python replay_adjust.py
