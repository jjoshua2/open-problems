# SPDX-License-Identifier: Apache-2.0
"""O-09 single-feature sweeps on the 26e neural cells at rs 30, 40, 50.

feature: strength (capped-term strength alpha, via the archived polynomial), charge (p[0], lowest charge shell),
         spin (p[8], lowest spin shell), allcharge (all p[0:8] scaled together), allspin (all p[8:16] scaled).
Usage: python sweep.py <feature> <rs>
Checkpoints each variant to ckpt/<feature>_<rs>.npz as soon as it is computed; reruns skip finished variants.
"""
import sys, time, resource
from o09common import *

feature, rs = sys.argv[1], int(sys.argv[2])
ck = HERE / 'ckpt'; ck.mkdir(exist_ok=True)
file = ck / f'{feature}_{rs}.npz'
base_par = rescale(rs)
p0 = base_par[2].copy()

if feature == 'strength':
    values = [0., .25, .5, .75, 1.]
elif feature == 'charge':
    values = [f * p0[0] for f in (0., .5, 1., 1.5, 2.)]
elif feature == 'spin':
    values = [f * p0[8] for f in (0., .5, 1., 1.5, 2.)] + [p0[8] + d for d in (-.02, -.01, .01, .02)]
elif feature == 'allcharge':
    values = [f for f in (0., .5, 1., 1.5, 2.)]
elif feature == 'allspin':
    values = [f for f in (0., .5, 1., 1.5, 2., 4., 8.)]
else:
    raise ValueError(feature)

y, x = positions(rs)
shape = y.shape[:2]
box = L * rs / 50
done = dict(np.load(file)) if file.exists() else {}

def key(v):
    return f'{v:.10g}'

def compute(v):
    if feature == 'strength':
        d = v - .5
        r = np.load(f'archive/n{rs}.npz')
        a = r['a']
        z = [np.load(f'archive/n{rs}_{j}.npz')['z'] for j in (0, 1)]
        half, full = [reduce(zz, a, d) for zz in z]
        base = np.stack([2 * d * a[:, :, 1], a[:, :, 0] + d * a[:, :, 2] + d * d * a[:, :, 3]], axis=-1)
        return half, full, base
    par = list(base_par)
    p = p0.copy()
    if feature == 'charge': p[0] = v
    elif feature == 'spin': p[8] = v
    elif feature == 'allcharge': p[:8] = v * p0[:8]
    elif feature == 'allspin': p[8:16] = v * p0[8:16]
    par[2] = p
    a = local(x, tuple(par), box)
    z = np.vstack([expand(x[i:i + 32], rs, box, a[i:i + 32], False) for i in range(0, len(a), 32)]).reshape(*shape, 4, 26)
    # strength fixed at the sampling midpoint 1/2 (delta = 0)
    half, full = reduce(z[:, :, 0], a[:, :4].reshape(*shape, 4), 0.), reduce(z[:, :, 1], a[:, :4].reshape(*shape, 4), 0.)
    base = np.stack([0 * a[:, 1], a[:, 0]], axis=-1).reshape(*shape, 2)
    return half, full, base

for v in values:
    k = key(v)
    if k + '/base' in done:
        continue
    t = time.time()
    half, full, base = compute(v)
    for nm, R in (('half', half), ('full', full)):
        for i, q in enumerate(R):
            done[f'{k}/{nm}/{i}'] = np.asarray(q)
    done[k + '/base'] = base
    tmp = file.with_suffix('.tmp.npz')
    np.savez_compressed(tmp, **done)
    tmp.replace(file)
    print(feature, rs, v, 'done', round(time.time() - t, 1), 's rss MB', round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024), flush=True)
print('finished', feature, rs, flush=True)
