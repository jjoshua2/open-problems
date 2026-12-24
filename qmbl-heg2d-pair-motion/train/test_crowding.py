"""python test_crowding.py TRAINING.npz INSTANCE.json : the term against tight clusters (state.crowding) in the sampler, the trainer and the engine, on
positions with three electrons pulled together, against state.py and automatic derivatives"""

import json
import sys

from cpsi import Psi
from engine import Engine
from model import *
import state

z = np.load(sys.argv[1], allow_pickle=True)
c = make_cfg(**json.loads(str(z['cfg'])))
f = state.build(json.load(open(sys.argv[2])))
p = {k[2:]: np.asarray(z[k], float) for k in z.files if k.startswith('p_')}
p['gd'] = np.array([20.0, 1.0])
x, r, L = z['x'][:12].copy(), np.random.default_rng(0), c.L * c.rs
for y in x:
    X = y.reshape(-1, 2)
    i = r.integers(c.n)
    d = X - X[i]
    d -= L * np.round(d / L)
    near = np.argsort((d**2).sum(1))[:3]
    X[near] = X[i] + d[near] * r.uniform(0.2, 0.7)
s1, l1 = map(np.asarray, f(p, x))
print('the term gives', (l1 - np.asarray(f({k: v for k, v in p.items() if k != 'gd'}, x)[1])).round(2))
s2, l2 = Psi(c, p)(x)
print('sampler %.1e, signs equal %s' % (abs(l1 - l2).max(), (s1 == s2).all()))
m = Model(c)
if 'cq' not in p:
    print('model %.1e' % max(abs(float(m.logpsi(p, jnp.asarray(y))[1]) - l) for y, l in zip(x, l1)))
one = lambda y: f(p, y[None])[1][0]
g = np.asarray(jax.vmap(jax.grad(one))(jnp.asarray(x)))
h = np.array([np.trace(jax.hessian(one)(jnp.asarray(y))) for y in x[:3]])
for real in ('float', 'double'):
    E = Engine(c, p, real)
    a, e = E.run(p, x, 1), E.energy(p, x[:3])
    k = e[3] + e[4]
    print(
        '%s: log|psi| %.1e, gradient %.1e of %.1e, kinetic energy %.1e of %.1f'
        % (real, abs(a[0] - l1).max(), abs(a[2] - g).max(), abs(g).max(), abs(k + 0.5 * (h + (g[:3] ** 2).sum(1))).max(), abs(k).max())
    )
