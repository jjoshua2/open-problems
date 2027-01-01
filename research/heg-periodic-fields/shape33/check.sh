#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
export PYTHONPATH=shape33:response33:matched33:dilation33:range12:flex24:motion:guide31:grid:day:follow:release:winding:spinsector:competition:lowq:spinfit:spectra:joint:response:exchange
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu
sha256sum --quiet -c shape33/analysis.sha256
sha256sum --quiet -c shape33/stopped.sha256
python3 -B shape33/verify_shape.py 2
python3 -B - <<'PY'
from pathlib import Path
import hashlib,json
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
p=Path('shape33')
fail=set()
for j in (1,2):
    a=json.loads((p/f'tails{j}.json').read_bytes())
    assert a['source']==sha(p/'tails_shape.py')
    assert set(a['data'])=={'G10','C10','G11','C11'}
    for k,d in a['data'].items():
        file=p/f'batch{j}'/(k+'.json')
        assert d['card']==sha(file)
        card=json.loads(file.read_bytes())
        assert {tuple(q['index']) for q in card['influence'].values()}=={tuple(q['index']) for q in d['samples']}
        for q in d['samples']:
            if any(not u['passed'] for u in q['checks']):
                fail.add((j,k,*q['index']))
b=json.loads((p/'divergence.json').read_bytes())
assert b['source']==sha(p/'node_followup.py') and b['stencil']==sha(Path('dilation33/refine.py'))
assert {(v['batch'],v['card'],*v['index']) for v in b['samples']}==fail=={(2,'G10',0,3045),(2,'G11',5,7002)}
for v in b['samples']:
    assert v['maximumStencilEffect']<1.e-9
    print('Retained failed stencils',v['card'],v['index'],v['shape']['finalError'],v['maximumStencilEffect'])
PY
