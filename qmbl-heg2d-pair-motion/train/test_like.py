"""python test_like.py STATE.npz : joint motion of equal spins (h0, h2, g0, g2 with random numbers) in the compiled engine against automatic differentiation of state.py, double precision"""
import json, sys, time
from vmc import *
from engine import Engine
import jax, jax.numpy as jnp
from state import build

s = dict(np.load(sys.argv[1], allow_pickle=True))
c = make_cfg(**json.loads(str(s['cfg'])))
p = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}
r = np.random.default_rng(0)
for size in (0.0, float(sys.argv[2]) if len(sys.argv) > 2 else 3e-3):
    q = {**p, **{k: size * r.normal(size=c.K) for k in ('h0', 'h2', 'g0', 'g2')}}
    x = np.asarray(s['x'][:6], float)
    f = build(dict(params=dict(N_up=c.nup, N_dn=c.n - c.nup, rs=c.rs)))
    v = lambda q, y: f(q, y[None])[1][0]
    j = {k: jnp.asarray(a) for k, a in q.items()}
    sg, la = f(j, jnp.asarray(x))
    g = jax.jit(jax.vmap(jax.grad(v, 1), (None, 0)))(j, jnp.asarray(x))
    o = jax.jit(jax.vmap(jax.grad(v, 0), (None, 0)))(j, jnp.asarray(x))
    eye = jnp.eye(2 * c.n)
    lap = jax.jit(lambda y: jax.lax.map(lambda e: jax.jvp(lambda z: jax.grad(v, 1)(j, z), (y,), (e,))[1] @ e, eye).sum())
    lap = np.array([lap(jnp.asarray(y)) for y in x])
    E = Engine(c, q, 'double')
    a, b, h, _ = E.run(q, x, 2)
    e = E.energy(q, x)
    print('size', size, 'log|psi| %.1e' % abs(a - la).max(), 'signs', bool((np.asarray(sg) == b).all()), 'gradient %.1e of %.1e' % (abs(h - g).max(), abs(g).max()), 'kinetic energy %.1e of %.2f' % (abs(e[3] + 0.5 * lap).max(), abs(lap).max()))
    print('  value only %.1e' % abs(E.run(q, x, 0)[0] - la).max(), ' numbers', {k: '%.1e' % (abs(E.numbers(q, x, [k]) - np.asarray(o[k]).reshape(len(x), -1)).max() / abs(np.asarray(o[k])).max()) for k in ('h0', 'h2', 'g0', 'g2', 'f0', 'u', 'cl', 'W0')}, flush=True)
    y = np.concatenate([np.asarray(s['x'], float)] * 2)[:4096]
    for Ef in (E, Engine(c, q)):
        t = [time.time()]
        for L in (0, 1, 2): Ef.run(q, y, L); t.append(time.time())
        Ef.energy(q, y); t.append(time.time()); print('  microseconds a walker:', np.round(np.diff(t) / len(y) * 1e6))
