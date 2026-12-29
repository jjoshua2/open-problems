# Replay from this directory after checking out the frozen solver branch.
set -eu
bash bootstrap.sh
python test_nodes.py
python - <<'PY'
from pathlib import Path
import json,numpy as np
for path in Path("out").glob("c-*.npz"):
    reference=Path('checks',path.stem+'.json')
    assert json.loads(reference.read_text())['passed']
    assert not np.load(path)['a'][:,5].any()
for n in ('64','96'):
    a=np.load(f"checks/direct{n}-weights.npz")
    b=np.load("checks/"+('c-pyrochlore-2x2x4_64' if n=='64' else 'c-shuriken_96')+"-70219-weights.npz")
    for k in b:
        np.testing.assert_array_equal(a[k],b[k])
PY
bash diagnostics.sh
