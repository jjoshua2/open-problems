#!/bin/bash
# Run in a disposable checkout. Rebuild the derived banks and overwrite results.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash compile.sh
mkdir -p .arc
python arc_path.py tilt plain cap train
python arc_guide.py tilt plain cap train
python arc_search.py
python arc_angular.py
python - <<'PY'
import arc_fit,arc_lock
import arc_metric
import numpy as np
from arc_results import read
from replay_modes import same
same(arc_metric.anchors(),read('gram'))
for k,d in arc_fit.test([12,16,18,20,22,24,28]).items():
    np.testing.assert_allclose(d['b'],read('positive')[str(k)]['b'],atol=1e-4,rtol=1e-4)
same({str(k):a for k,a in arc_lock.plan()['pred'].items()},read('fresh_lock')['pred'])
PY
if [[ ${1:-} == --sample ]]; then
    python arc_draw.py fresh 1781500
    python arc_draw.py far 1781600
    python arc_density.py sample
    python arc_bridge.py sample
    python arc_balance.py sample
    python arc_metric.py sample
fi
python - <<'PY'
from arc_score import raw_bank,locked
for name in ['fresh','far']:raw_bank(name,list(map(int,locked(name)['pred'])))
PY
python arc_density.py bank
python arc_score.py fresh far dense
python arc_components.py
python arc_tangent.py dense train cap
python arc_overlap.py
python arc_bridge.py bank
python arc_balance.py bank
python arc_metric.py bank
python arc_check.py fresh far dense bridge balance metric
python arc_results.py
python arc_prices.py
python arc_residual.py
python replay_arc.py
