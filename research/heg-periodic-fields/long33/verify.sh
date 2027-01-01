#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
sha256sum --quiet -c long33/analysis.sha256
sha256sum --quiet -c long33/first.sha256
python3 -B long33/verify_long.py 2
python3 -B long33/long_table.py
python3 -B - <<'PY'
from pathlib import Path
import hashlib,json
d=Path('long33')
for p in (d/'first').iterdir():
    assert p.read_bytes()==(d/'batch1'/p.name).read_bytes()
f=json.loads((d/'finer.json').read_bytes())
assert f['script']==hashlib.sha256((d/'finer.py').read_bytes()).hexdigest()
assert f['stencil']==hashlib.sha256(Path('dilation33/refine.py').read_bytes()).hexdigest()
assert len(f['points'])==1
q=f['points'][0]
assert q['index']==[3,7376]
assert q['bank']==json.loads((d/'batch2/fresh128G11.json').read_bytes())['bank']
for s,expected in [('shared',2.05736741918372e-5),('local',4.026619535579812e-5)]:
    assert not q[s]['passDivergence']
    assert abs(max(abs(a['kineticDivergenceError']) for a in q[s]['stencils'] if a['h']==.0000625)-expected)<1.e-12
print('Long checks passed with the recorded stencil warning')
PY
