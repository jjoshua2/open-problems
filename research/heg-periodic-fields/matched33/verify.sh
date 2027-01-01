#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
for j in 1 2 3; do sha256sum --quiet -c "matched33/b$j.sha256"; done
sha256sum --quiet -c matched33/analysis.sha256
python3 -B matched33/reduce.py
python3 -B matched33/tables.py
python3 -B - <<'PY'
import json,hashlib,pathlib
root=pathlib.Path('matched33')
cards=[]
for j in range(4):
    probe=json.loads((root/f'points{j}.json').read_bytes())
    assert probe['script']==hashlib.sha256((root/'endpoints.py').read_bytes()).hexdigest()
    data=root/f'batch{j}' if j else pathlib.Path('dilation33/data')
    for k,g in probe['checks'].items():
        source=json.loads((data/(k+'.json')).read_bytes())
        assert source['bank']==g['bank']
        for t in g['tests']:
            assert t['passed'] and t['errors'][1]['maximum']<.00046
            assert t['errors'][1]['grad']<1.3e-8
            assert len(t['traces'])==2 and all(len(col)==2 for col in t['traces'])
        if k=='directC11':
            assert len(g['tests'])==2 and len(g['splitMax'])==2
            assert sorted(g['splitMax'])==sorted(t['index'] for t in g['tests'])
            assert g['anchors']['maxReconstruction']<1e-6
    if j: cards.append(json.loads((data/'receipt.json').read_bytes()))
assert all(c['binary']==cards[0]['binary'] for c in cards)
print('Matched checks passed')
PY
