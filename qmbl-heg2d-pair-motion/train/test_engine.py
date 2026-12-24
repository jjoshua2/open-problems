"""python test_engine.py TRAINING.npz : the compiled engine against the trainer's JAX functions in double precision, and their speed"""

import os

os.environ['XLA_FLAGS'] = '--xla_force_host_platform_device_count=1 --xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
import json
import sys
import time

from model import *
from engine import Engine

s = dict(np.load(sys.argv[1], allow_pickle=True))
c = make_cfg(**json.loads(str(s['cfg'])))
p = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}
x = s['x'][:20]
m, e = Model(c), Engine(c, p)
keys = sorted(p)
jp = {k: jnp.asarray(v) for k, v in p.items()}
f = jax.jit(jax.vmap(lambda x: (m.logpsi(jp, x), jax.grad(lambda y: m.logpsi(jp, y)[1])(x), jax.grad(lambda q: m.logpsi(q, x)[1])(jp))))
(sg, la), g, o = f(jnp.asarray(x))
o = np.concatenate([np.asarray(o[k]).reshape(len(x), -1) for k in keys], 1)
t = time.time()
la2, sg2, g2, o2 = e.run(p, x, 2)
o2 = e.numbers(p, x, keys)
print('log|psi|: largest difference %.1e, signs equal %s' % (abs(la2 - la).max(), bool((sg2 == sg).all())))
print('gradient over the electrons: largest difference %.1e of %.1e' % (abs(g2 - g).max(), abs(g).max()))
bad = {}
for k in keys:
    i = sum(np.size(p[q]) for q in keys[: keys.index(k)])
    a, b = o[:, i : i + np.size(p[k])], o2[:, i : i + np.size(p[k])]
    bad[k] = abs(a - b).max() / max(abs(a).max(), 1e-12)
print('gradient over the numbers, largest relative difference by block:', {k: float('%.1e' % v) for k, v in sorted(bad.items(), key=lambda t: -t[1])[:8]})
V = ewald_fn(c)
la, g, l, v = [np.asarray(a) for a in jax.jit(lambda x: jax.lax.map(lambda x: (*m.lap(jp, x), V(x)), x))(jnp.asarray(x[:12]))]
parts = -0.5 * l / c.rs**2, -0.5 * (g * g).sum(1) / c.rs**2
E = {real: Engine(c, p, real) for real in ('float', 'double')}
for real in E:
    q = E[real].energy(p, x[:12])
    print(
        'local energy with products in %-6s: largest difference %.1e of %.3f, its Laplacian %.1e, its gradient %.1e'
        % (real, abs(q[0] - sum(parts) - v).max(), abs(parts[0]).max(), abs(q[3] - parts[0]).max(), abs(q[4] - parts[1]).max())
    )
x = np.concatenate([s['x']] * 4)[:2048]
for level, name in enumerate(('value', 'with gradient', 'with numbers')):
    t = time.time()
    e.run(p, x, level)
    print('%-14s %.1f microseconds a walker, all threads' % (name, (time.time() - t) / len(x) * 1e6))
for real in E:
    t = time.time()
    E[real].energy(p, x[:1024])
    print('energy, %-6s %.1f microseconds a walker, all threads' % (real, (time.time() - t) / 1024 * 1e6))
