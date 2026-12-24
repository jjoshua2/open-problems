"""energies of several states on the same samples, drawn from the mean of their densities: python compare.py batches moves A.npz B.npz ... (NW walkers, NDEV devices)
prints each energy and the differences from the first state, in uHa per electron"""

import os

os.environ.setdefault(
    'XLA_FLAGS', '--xla_force_host_platform_device_count=%s --xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1' % os.environ.get('NDEV', '4')
)
import sys, time, json, numpy as np, jax, jax.numpy as jnp
from model import *

nb, mv, fs = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3:]
t0 = time.time()
ND = jax.local_device_count()
nw = int(os.environ.get('NW', 1024))
P = []
key = jax.random.PRNGKey(int(os.environ.get('SEED', 1)))
for f in fs:
    z = dict(np.load(f, allow_pickle=True))
    if 'cfg' in z:
        P.append({k[2:]: jnp.asarray(v) for k, v in z.items() if k.startswith('p_')})
        c = make_cfg(**json.loads(str(z['cfg'])))
        x0 = z['x']
    else:
        P.append({k: jnp.asarray(v) for k, v in z.items() if k not in ('x', 'keys')})
m = Model(c)
L = c.L * c.rs
ef = eloc_fn(m)
cap2 = 25 * (5 / c.rs) ** 1.55
n = c.n


def lg(x):
    return 0.5 * jax.nn.logsumexp(2 * jnp.stack([m.logpsi(p, x)[1] for p in P]))


vg = jax.value_and_grad(lg)
lim = lambda v: v / jnp.sqrt(1 + jnp.sum(v * v) / cap2)


def chain(x, key, tau, k_):
    l, g = vg(x)

    def step(s, k):
        x, l, g = s
        k1, k2 = jax.random.split(k)
        y = x + tau * lim(g) + jnp.sqrt(tau) * jax.random.normal(k1, x.shape)
        l2, g2 = vg(y)
        q = (-jnp.sum((x - y - tau * lim(g2)) ** 2) + jnp.sum((y - x - tau * lim(g)) ** 2)) / (2 * tau)
        a = jnp.log(jax.random.uniform(k2)) < 2 * (l2 - l) + q
        return (jnp.where(a, y, x), jnp.where(a, l2, l), jnp.where(a, g2, g)), a

    (x, _, _), a = jax.lax.scan(step, (x, l, g), jax.random.split(key, k_))
    return x - L * jnp.floor(x / L), a.mean()


move = jax.pmap(lambda x, k, tau, k_: jax.lax.map(lambda t: chain(t[0], t[1], tau, k_), (x, k)), in_axes=(0, 0, None, None), static_broadcasted_argnums=3)
meas = jax.pmap(lambda x: jax.lax.map(lambda y: (lg(y), [ef(p, y) for p in P]), x))
sh = lambda x: jnp.asarray(x).reshape(ND, -1, *x.shape[1:])
x = x0[np.random.default_rng(5).choice(len(x0), nw, replace=len(x0) < nw)]
tau = float(os.environ.get('TAU', 0.6 * (c.rs / 5) ** 1.55))
for i in range(5):
    key, k = jax.random.split(key)
    x, a = move(sh(np.asarray(x)), sh(jax.random.split(k, nw)), tau, 20)
    x = np.asarray(x).reshape(nw, -1)
    tau *= float(np.exp(np.mean(a) - 0.65))
R = []
for i in range(nb):
    key, k = jax.random.split(key)
    x, a = move(sh(np.asarray(x)), sh(jax.random.split(k, nw)), tau, mv)
    x = np.asarray(x).reshape(nw, -1)
    g, r = meas(sh(x))
    g = np.asarray(g).ravel()
    e = np.array([np.asarray(q[0]).ravel() for q in r]) / n * 1e6
    w = np.exp(2 * (np.array([np.asarray(q[1]).ravel() for q in r]) - g))
    md = np.median(e, 1)[:, None]
    s = np.median(abs(e - md), 1)[:, None]
    R.append(((w * np.clip(e, md - 40 * s, md + 40 * s)).sum(1), w.sum(1)))
    q = np.array([v[0] for v in R])
    v = np.array([v[1] for v in R])
    E = q.sum(0) / v.sum(0)
    d = (q - v * E) / v.mean(0)
    if i > 1 and (i % 5 == 4 or i == nb - 1):
        er = lambda u: u.std(0, ddof=1) / np.sqrt(len(R))
        print(
            'batch %d %.0fs acc %.2f: ' % (i + 1, time.time() - t0, np.mean(a))
            + '  '.join('%.1f +- %.1f' % (E[j], er(d[:, j])) for j in range(len(P)))
            + '  | from the first: '
            + '  '.join('%.2f +- %.2f' % (E[j] - E[0], er(d[:, j] - d[:, 0])) for j in range(1, len(P))),
            flush=True,
        )
