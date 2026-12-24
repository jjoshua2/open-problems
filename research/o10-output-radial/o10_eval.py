# O-10: w=0.25*rs=10 bohr, both outer families, 21P rs40, fresh seed draws in o10draws/
# Adapted from radial_fix.py evaluate_cell (same estimator), coef loop + single width.
import sys, json
sys.argv = [sys.argv[0], '21_P_21_0_40']
from data import *
from generate import fields, features, mul, dot
from radial_fix import radial
from geometry import run as geom_run
import os
if not os.path.exists('o10draws/21_P_21_0_40_8.npz'):
    geom_run('21_P_21_0_40', 'o10draws')

k = '21_P_21_0_40'; folder = 'o10draws'
n, r, _ = dims(k); up = int(k.split('_')[2]); L = r * np.sqrt(n * np.pi)
s = 1e6 / (2 * n * L**2); width = 0.25 * r
raw = np.load(folder + '/' + k + '.npz')['rows']
print('seed', int(np.load(folder + '/' + k + '.npz')['seed']), 'raw', raw.shape)

def batch(rawb, coef):
    x = rawb[:, 2:2+2*n].copy().reshape(-1, n, 2); u = rawb[:, 2+2*n:].copy()
    f, g = features(x, L, r)
    a0, b0 = radial(x, L, up, width)
    grad = np.stack([u + g[:, :, ids] @ coef, b0], axis=2)
    log = 2 * f[:, ids] @ coef
    y = x.copy(); v = u.copy()
    for _ in range(8):
        D, H = fields(y, v, n/26)[2:4]
        J = np.eye(2*n) + H/8
        log += np.linalg.slogdet(J)[1]
        grad = np.linalg.solve(J, grad); v = mul(J, v); y += D.reshape(y.shape)/8
    A, B = radial(y, L, up, width)
    q = B - grad[:, :, 1]
    e = s * (2*dot(grad[:, :, 0], q) + dot(q, q) - 2*(dot(v, B) - dot(u, b0)))
    return np.column_stack([log + 2*(A - a0), e, log])

out = {}
for name, coef in [('reciprocal', reciprocal(40)), ('spectral', spectral)]:
    flat = raw.reshape(-1, raw.shape[-1])
    a = np.vstack([batch(flat[i:i+32], coef) for i in range(0, len(flat), 32)]).reshape(*raw.shape[:2], 3)
    y = evaluate(fresh(k, folder)[1][-1], coef)
    np.testing.assert_allclose(a[:, :, 2], y[:, :, 0], atol=1e-8)
    val = np.stack([a[:, :, 0], a[:, :, 1] + y[:, :, 1]], -1)
    b = stats(val); base = stats(y)
    splits={}
    for nm,sl in [('chains0_11',slice(0,12)),('chains12_23',slice(12,24)),('even',slice(0,24,2)),('odd',slice(1,24,2))]:
        splits[nm]=gain(stats(val[sl]),stats(y[sl]))
    out[name] = dict(saving=gain(b, base), ess=b[3], peak=b[5], splits=splits,
                     base_energy=base[0], radial_energy=b[0], width=width)
    print(name, out[name], flush=True)
json.dump(out, open('../../o10_result.json', 'w'), indent=1, default=lambda x: x.tolist())
print(json.dumps(out, indent=1, default=lambda x: x.tolist()))
