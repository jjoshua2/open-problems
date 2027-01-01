#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
export PYTHONPATH=quarter33:pulse33:shape33:response33:matched33:guide31:grid
export PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES='' JAX_PLATFORMS=cpu
sha256sum --quiet -c quarter33/analysis.sha256
python3 -B quarter33/audit11.py 2
python3 -B quarter33/groups.py 2
python3 -B - <<'PY'
from pathlib import Path
import hashlib
from audit11 import compare,read
p=Path('quarter33')
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
first=read(p/'summary1.json')
result=read(p/'summary2.json')
compare(first['fresh'],result['repeats'][0])
worst=0.
for j in (1,2):
    path=p/f'batch{j}'/'C11.json'
    r=read(path)
    a=read(p/f'stencils{j}.json')
    assert a['source']==sha(p/'fd.py')
    d=a['data']['C11']
    assert sha(path)==d['card']
    assert {tuple(q['index']) for q in r['influence'].values()}=={tuple(q['index']) for q in d['samples']}
    for point in d['samples']:
        for key in point['which']:
            assert point['row']==r['influence'][key]['row']
        trace=point['checks'][1]
        assert trace['h']==.001 and trace['passed']
        worst=max(worst,trace['maximum'])
    print(j,'E',r['stats']['E']['value'],'tau',r['stats']['E']['tau'],'ESS/s',r['stats']['E']['ESSperSecond'],
          'energy variance',r['stats']['E']['influenceVariance'],'B Rhat',r['block']['rhat'][3],
          'max shares',[(k,v['squareShare']) for k,v in r['influence'].items()])
    print('weights',r['weights']['E'],'flags',r['flags'])
print('maximum .001 reconstruction error',worst)
PY
python3 -B quarter33/centers.py
python3 -B quarter33/weak.py
python3 -B quarter33/trends.py
python3 -B - <<'PY'
from audit11 import OUT,read,sha
from pathlib import Path
a=read(OUT/'axis.json')
assert sha(OUT/'axis_check.py')==a['source']
b=read(OUT/'parts2.json')['inputs']
assert len(a['checks'])==len(b)==5
for r,q in zip(a['checks'],b):
    assert sha(Path(q['card']))==r['digest']==q['sha']
    assert r['regular']==512 and r['count']>=512
    card=read(Path(r['card']))
    assert {tuple(z['index']) for z in card['influence'].values()}==set(map(tuple,r['maxima']))
    assert r['stencils'][1]['step']==.001
    assert max(v['maxError'] for v in r['stencils'])<1.e-6
print('signed directional probes',sum(z['count'] for z in a['checks']))
PY
