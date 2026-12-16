#!/bin/bash
# Run only on a disposable checkout. Replaces raw samples if --sample is specified.
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
bash compile.sh
if [[ "${1:-}" == --sample ]]; then
    python size_rule.py
    for module in common_seed fix_spin half_spin holdout corrected; do python "$module.py" setup; done
    python test_density.py setup
    for k in 29_P_29_0_20 29_P_29_0_40; do python test_density.py "$k"; done
    for k in 37_P_37_0_30 42_P_21_21_30; do
        python draw_size.py "$k"
        python common_seed.py "$k"
    done
    for k in 37_P_37_0_30 37_P_37_0_40 42_P_21_21_20; do python fix_spin.py "$k"; done
    for k in 37_P_37_0_30 37_P_37_0_40 37_P_37_0_20; do python half_spin.py "$k"; done
    for k in long40 from21 from26; do python holdout.py "$k"; done
    for k in long29 capped; do python corrected.py "$k"; done
else
    # Generate _safe.py using the original cap code without replacing checkpoints.
    python - <<'PY'
from corrected import *
import numpy as np
original=np.savez
def check(path,**kw):
    saved=dict(np.load(path))
    assert set(saved)==set(kw)
    for j,v in kw.items():np.testing.assert_allclose(v,saved[j])
np.savez=check
try:prepare_cap()
finally:np.savez=original
PY
fi
python size_eval.py
python size_checks.py
echo 'For 37/40 ignore historical minus_fitted and fitted fields. Use corrected.json only.'
for module in common_seed fix_spin half_spin holdout corrected; do
    python "$module.py" report
    python "$module.py" check
done
python tail.py
python active_check.py
python density_path.py
python test_density.py report
python test_density.py check
python compare_mae.py
python convention.py
python contact_energy.py 26_P_13_13_15 draws .8 6
python contact_energy.py 26_P_13_13_15 draws 1 6
python contact_energy.py 42_P_21_21_1 draws .8 6
python contact_energy.py 42_P_21_21_1 repeat .8 8
python contact_verify.py 26_P_13_13_15
python contact_verify.py 42_P_21_21_1
python rare_stats.py
python replay.py
