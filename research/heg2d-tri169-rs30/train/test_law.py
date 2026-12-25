"""python test_law.py TRAINING.npz INSTANCE.json : the law of all lifts, with random numbers, in a state with opposite spins:
state.py against a plain sum over every lift; the sampler's and the trainer's compiled code against state.py; the Laplacian against automatic derivatives"""

import json
import sys

from cpsi import Psi
from engine import Engine
from model import *
import state

z = np.load(sys.argv[1], allow_pickle=True)
c = make_cfg(**json.loads(str(z['cfg'])))
f = state.build(json.load(open(sys.argv[2])))
p = {k[2:]: z[k] for k in z.files if k.startswith('p_')}
p['cq'] = np.random.default_rng(1).normal(size=(len(LAW_B), len(LAW_S)))
x = z['x'][:16]

# plain sum: every pair of occupied waves k, l and every pair of empty waves with the same total momentum
u, L, top = 4 * np.pi / c.n, c.L, int(state.LAW_TOP * c.n / (4 * np.pi))
m = np.stack(np.meshgrid(*[np.arange(-13, 14)] * 2, indexing='ij'), -1).reshape(-1, 2)
m = m[np.argsort((m**2).sum(1), kind='stable')]
M, Y = Model(c), []
M.lifts = lambda p, X: Y.append(np.asarray(X)) or 0.0  # hands out the moved coordinates
q = {k: jnp.asarray(v) for k, v in p.items() if k != 'cq'}
q.setdefault('cl', jnp.zeros(1))
worst = 0
for y in x[:3]:
    M.logpsi(q, jnp.asarray(y))
    X, ways = Y[-1], []
    for v, n in ((X[: c.nup], c.nup), (X[c.nup :], c.n - c.nup)):
        A = np.linalg.inv(np.exp(2j * np.pi / L * v @ m[:n].T))
        R = np.exp(2j * np.pi / L * v @ m[n:].T).T @ A.T  # [empty wave, occupied wave]
        d = (m[n:] ** 2).sum(1)[:, None] - (m[:n] ** 2).sum(1)
        ways.append((R, d, n))
    (Ru, du, nu), (Rd, dd, nd) = ways
    place, total = {tuple(k): i for i, k in enumerate(m[nd:])}, 0
    for a, k in enumerate(m[:nu]):
        for i, K in enumerate(m[nu:]):
            if du[i, a] > top:
                continue
            for b, l in enumerate(m[:nd]):
                j = place.get(tuple(k + l - K))
                if j is None or dd[j, b] > top:
                    continue
                D, q2 = (du[i, a] + dd[j, b]) * u, ((K - k) ** 2).sum() * u
                total += (np.exp(-np.multiply(LAW_B, D)) @ p['cq'] @ np.exp(-np.multiply(LAW_S, q2))) * Ru[i, a] * Rd[j, b] / (np.pi * c.n)
    worst = max(worst, abs(total - float(law(p['cq'], jnp.asarray(X), c.nup, M.k))))
print('state.law against the plain sum: largest difference %.1e, last value %.3f' % (worst, total.real))

s1, l1 = map(np.asarray, f(p, x))
s2, l2 = Psi(c, p)(x)
print('sampler: log|psi| %.1e, signs equal %s' % (abs(l1 - l2).max(), (s1 == s2).all()))
one = lambda p, y: f(p, y[None])[1][0]
g = np.asarray(jax.vmap(jax.grad(one, 1), (None, 0))(p, jnp.asarray(x)))
o = np.asarray(jax.vmap(jax.grad(lambda q, y: one({**p, 'cq': q}, y)), (None, 0))(jnp.asarray(p['cq']), jnp.asarray(x))).reshape(len(x), -1)
h = np.array([np.trace(jax.hessian(one, 1)(p, jnp.asarray(y))) for y in x[:2]])
for real in ('float', 'double'):
    E = Engine(c, p, real)
    a, e = E.run(p, x, 1), E.energy(p, x[:2])
    print(
        '%s: log|psi| %.1e, gradient %.1e of %.1e, over the 12 numbers %.1e of %.1e, kinetic energy %.1e of %.3f'
        % (
            real,
            abs(a[0] - l1).max(),
            abs(a[2] - g).max(),
            abs(g).max(),
            abs(E.numbers(p, x, ['cq']) - o).max(),
            abs(o).max(),
            abs(e[3] + e[4] + 0.5 * (h + (g[:2] ** 2).sum(1))).max(),
            abs(e[3] + e[4]).max(),
        )
    )
