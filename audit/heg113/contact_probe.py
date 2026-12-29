"""Compare the two wave functions on identical ordered and crowded positions."""
import json
import sys
import numpy as np

from contact import closer
from train import Engine, load

s, i, p = load(sys.argv[1])
fixed = dict(np.load(sys.argv[2], allow_pickle=False))
assert p.keys() == fixed.keys()
for key in p:
    if key == 'u2':
        assert np.sum(p[key] != fixed[key]) == 1
    else:
        np.testing.assert_array_equal(p[key],fixed[key])
E = Engine(i,p,'double')
x = s['x'][:16]
y = np.random.default_rng(750413).random((16,E.n,2))*E.cell.box*E.rs
report = {}
for case, z in [('ordered',x),('uniform',y.reshape(16,-1))] + [
    (str(d), closer(E,x,d,True)) for d in (0.2,0.5,0.8,1.0,1.5)]:
    a, b = [E.run(v,z)[:2] for v in (p,fixed)]
    d = b[0] - a[0]
    assert np.isfinite(d).all()
    report[case] = dict(sign_mismatches=int(sum(a[1]!=b[1])), median=float(np.median(d)),
                        min=float(d.min()),max=float(d.max()),n=len(d))
print(json.dumps(report,indent=2,allow_nan=False))
