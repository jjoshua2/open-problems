#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu
export PYTHONPATH=response33:matched33:dilation33:range12:flex24:motion:guide31:grid:day:follow:release:winding:spinsector:competition:lowq:spinfit:spectra:joint:response:exchange
sha256sum --quiet -c response33/analysis.sha256
python3 -B response33/replay_response.py 2
python3 -B response33/parts.py
python3 -B - <<'PY'
from pathlib import Path
import json,hashlib
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
p=Path('response33')
for j in (1,2):
    a=json.loads((p/f'tails{j}.json').read_text())
    assert a['source']==sha(p/'signed_response.py')
    assert set(a['data'])=={'G10','C10','G11','C11'}
    for k,z in a['data'].items():
        card=p/f'batch{j}'/(k+'.json')
        assert z['card']==sha(card)
        d=json.loads(card.read_text())
        assert {tuple(v['index']) for v in d['influence'].values()}=={tuple(s['index']) for s in z['samples']}
        assert all(c['passed'] for s in z['samples'] for c in s['checks'])
        t=json.loads((p/f'parts{j}{k}.json').read_text())
        assert t['projection']==sha(p/('project'+k[0]+'.json'))
        assert t['source']==sha(p/'parts.py')
        assert abs(t['results']['val'][0]-d['stats']['gainPrice']['value'][0])<1.e-7
        assert t['quadratureChange']<1.e-7
print('Signed influence locations, path allocations and source hashes checked')
PY
