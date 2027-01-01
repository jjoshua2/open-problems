#!/usr/bin/env bash
set -euo pipefail
export PYTHONPATH=pulse33:shape33:response33:matched33:guide31:grid
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu
sha256sum --quiet -c pulse33/analysis.sha256
python3 -B pulse33/verify_pulse.py
python3 -B - <<'PY'
import hashlib,json
from pathlib import Path
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
p=Path('pulse33')
a=json.loads((p/'stencils.json').read_bytes())
assert a['source']==sha(p/'tail_pulse.py')
assert set(a['data'])=={'G10','G11','C10','C11'}
for k,z in a['data'].items():
    f=p/'fresh'/(k+'.json')
    assert z['card']==sha(f)
    r=json.loads(f.read_bytes())
    assert {tuple(v['index']) for v in r['influence'].values()}=={tuple(v['index']) for v in z['samples']}
    assert all(q['passed'] for v in z['samples'] for q in v['checks'])
print('strong guide stencils checked')
PY
