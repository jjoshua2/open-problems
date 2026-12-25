"""python rule.py TRAINING.npz [...] : the trained numbers of the pair lifts as a smooth rule, -c x area / usual bracket = g exp(-b D) (1 - a exp(-s q^2)),
with the lift energy D and the transfer q in units of rs; and what is left in the strongest classes"""

import sys
from vmc import *
from scipy.optimize import least_squares

for name in sys.argv[1:]:
    s = dict(np.load(name, allow_pickle=True))
    c = make_cfg(**json.loads(str(s['cfg'])))
    p = unflat(s['avg'], {k[2:]: np.asarray(v) for k, v in s.items() if k.startswith('p_')}, [str(k) for k in s['keys']])
    m = Model(c)
    p = {k: jnp.asarray(v) for k, v in p.items()}
    off = {**p, **{k: 0 * p[k] for k in ('f0', 'f2', 'e0', 'e2', 'cl')}}
    (a, la), (b, lb) = jax.jit(jax.vmap(lambda x: (m.logpsi(p, x), m.logpsi(off, x))))(jnp.asarray(s['x'][:512]))
    bracket = np.asarray(a * b * jnp.exp(la - lb))
    t = lift_table(c.nup, c.n - c.nup, p['cl'].size)
    u = (2 * np.pi / c.L) ** 2
    D, q2 = t['lab'][:, 0] * u, t['lab'][:, 1] * u
    y = -np.asarray(p['cl']) * np.pi * c.n / np.median(bracket)
    w = np.sqrt(np.bincount(t['c'], minlength=len(y)) * D)  # what a class adds to the energy goes like members x lift energy x number^2
    f = lambda v: v[0] * np.exp(-v[1] * D) * (1 - v[2] * np.exp(-v[3] * q2))
    r = least_squares(lambda v: w * (f(v) - y), [6, 0.6, 1.1, 1])
    e = np.sqrt(np.diag(np.linalg.inv(r.jac.T @ r.jac)) * 2 * r.cost / (len(y) - 4))
    print(
        f'{c.n} electrons, rs {c.rs:g}: bracket {np.median(bracket):.3f}, spread {1.4826 * np.median(abs(bracket - np.median(bracket))):.3f};',
        'g %.2f(%.0f) b %.3f(%.0f) a %.2f(%.0f) s %.2f(%.0f)' % tuple(v for i in range(4) for v in (r.x[i], e[i] * (1000 if i == 1 else 100))),
        'explains %.1f%% of the weighted square' % (100 * (1 - 2 * r.cost / ((w * y) ** 2).sum())),
    )
    for i in np.argsort(-w * abs(y))[:8]:
        print('   D %.2f  q %.2f  shells %s  trained %.2f  rule %.2f' % (D[i], q2[i] ** 0.5, t['lab'][i, 2:].tolist(), y[i], f(r.x)[i]))
