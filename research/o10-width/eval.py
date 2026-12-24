# Width law c(rs)=(rs/15)^0.75, w=c*sqrt(rs); neighbours law/sqrt2, law*sqrt2; quarter-rs control.
# Both families, same fresh draws, paired reweighted estimator as radial_fix.py/O-10.
import sys, json, os
cell = sys.argv[1]; rs = float(cell.rsplit('_',1)[1])
sys.argv = [sys.argv[0], cell]
from data import *
from generate import fields, features, mul, dot
from radial_fix import radial
from geometry import run as geom_run
folder = '/home/hatch/workspace/qmbl-o10-width/draws'
if not os.path.exists(folder + '/' + cell + '_8.npz'):
    geom_run(cell, folder)
n, r, _ = dims(cell); up = int(cell.split('_')[2]); L = r * np.sqrt(n * np.pi)
s = 1e6 / (2 * n * L**2)
claw = (r/15)**0.75
widths = {'law_div_sqrt2': claw/np.sqrt(2)*np.sqrt(r), 'law': claw*np.sqrt(r),
          'law_mul_sqrt2': claw*np.sqrt(2)*np.sqrt(r), 'quarter_rs': 0.25*r}
raw = np.load(folder + '/' + cell + '.npz')['rows']
print(cell, 'claw', claw, 'widths', widths, 'raw', raw.shape, flush=True)
def batch(rawb, coef, width):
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
out = {'cell': cell, 'rs': r, 'claw': claw, 'widths': widths, 'families': {}}
for name, coef in [('reciprocal', reciprocal(r)), ('spectral', spectral)]:
    flat = raw.reshape(-1, raw.shape[-1])
    y = evaluate(fresh(cell, folder)[1][-1], coef)
    base = stats(y); fam = {'base_energy': base[0], 'widths': {}}
    vals = {}
    for wname, width in widths.items():
        a = np.vstack([batch(flat[i:i+32], coef, width) for i in range(0, len(flat), 32)]).reshape(*raw.shape[:2], 3)
        np.testing.assert_allclose(a[:, :, 2], y[:, :, 0], atol=1e-8)
        val = np.stack([a[:, :, 0], a[:, :, 1] + y[:, :, 1]], -1)
        vals[wname] = val
        b = stats(val)
        fam['widths'][wname] = dict(saving=gain(b, base), ess=b[3], peak=b[5], energy=b[0])
        print(name, wname, fam['widths'][wname], flush=True)
    # paired neighbour-minus-law saving differences via gain() on val pairs
    for nb in ['law_div_sqrt2', 'law_mul_sqrt2', 'quarter_rs']:
        d = gain(stats(vals[nb]), stats(vals['law']))
        fam['widths'][nb]['minus_law'] = d
        print(name, nb, 'minus law', d, flush=True)
    out['families'][name] = fam
json.dump(out, open('/home/hatch/workspace/qmbl-o10-width/result_' + cell + '.json', 'w'), indent=1,
          default=lambda x: x.tolist())
print(json.dumps(out, indent=1, default=lambda x: x.tolist()))
