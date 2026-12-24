"""engine.cpp against automatic differentiation of state.py: value, sign, gradient, derivatives over the numbers, Laplacian"""
import sys
import time

import jax
import jax.numpy as jnp
import numpy as np

import engine  # finds state.py
import state


def numbers(c, rng, rounds, ch, K, shells, gr, lr, first, size=0.15):
    G, L = ch * gr, ch * lr
    p = {'a': 0.4, 'c': -0.3 * rng.random(shells), 'b': 0.1 * rng.standard_normal(shells), 'first': first, 'reach': 0.8 * c.rc, 'top': np.stack([[0.7, 0.5]] * rounds)}
    for s in range(rounds):
        p |= {f'u{s}': size * rng.standard_normal((ch, K)), f'h{s}': rng.random(G), f'H{s}': size * rng.standard_normal(G * (G + 1) // 2), f'V{s}': size * rng.standard_normal(G * (G + 1) // 2)}
        p |= {f'W{s}': size / 4 * rng.standard_normal(L * (L + 1) // 2), f'e{s}': size * rng.standard_normal(G), f'E{s}': size * rng.standard_normal((G, G)), f'B{s}': size / 3 * rng.standard_normal((L, G))}
        p |= {f'{k}{s}': size / 2 * rng.standard_normal((G, G)) for k in 'CAL'}
    return p


def waves(c, count):
    """closed shell of plane waves: 1, cos, sin"""
    w = [np.zeros(c.dim + 1)]
    for k in c.k[: (count - 1) // 2]:
        w += [np.append(k, 0.0), np.append(k, -np.pi / 2)]
    return np.array(w)


def cases():
    rng = np.random.default_rng(1)
    q = lambda l, u, d, rs: {'lattice': l, 'params': {'N_up': u, 'N_dn': d, 'rs': rs}}
    for name, ins, ch, extra, kw in [
        ('bcc 16 alike, sites', q('bcc', 16, 0, 80), 1, 0, dict(rounds=3, K=5, shells=2, gr=3, lr=2, first=1)),
        ('sc 7+7, waves', q('sc', 7, 7, 5), 2, 7, dict(rounds=2, K=5, shells=1, gr=2, lr=1, first=0)),
        ('square 9+9, waves, one kind', q('square', 9, 9, 10), 1, 9, dict(rounds=3, K=6, shells=3, gr=3, lr=2, first=1)),
        ('triangular 12+12, sites and a wave', q('triangular', 12, 12, 40), 2, 1, dict(rounds=2, K=6, shells=2, gr=2, lr=2, first=1)),
        ('fcc 14 alike, one round, no sums', q('fcc', 14, 0, 30), 1, 0, dict(rounds=1, K=5, shells=2, gr=0, lr=0, first=1)),
    ]:
        c = state.Cell(ins['lattice'], ins['params']['N_up'] + ins['params']['N_dn'])
        p = numbers(c, rng, ch=ch, **kw)
        spins, nup = 1 + (ins['params']['N_dn'] > 0), ins['params']['N_up']
        if extra < nup:
            p['site'] = rng.random((spins, nup - extra, c.dim)) * c.box
            p['lattice'] = np.linalg.inv(c.k[: c.dim] if c.dim == 2 and ins['lattice'] != 'square' else np.eye(c.dim) * 2 * np.pi * 2 / c.box).T * 2 * np.pi
            p['down'] = np.array([1.0, -1.0, 1.0][: c.dim])
            p |= {'order': np.concatenate([c.k[3:8], np.array([[1.0], [-1.0], [1.0], [1.0], [-1.0]])], 1), 'pull': np.array([0.7, 0.4]), 'star': np.array([0, 0, 1, 1, 1])}
            S = kw['rounds']
            p |= {'f': rng.standard_normal((S + 1, 2, 3)), 'm': 3 * rng.standard_normal((S, 2, 3))}
        if extra:
            p['waves'] = np.stack([waves(c, extra) if extra > 1 else np.array([[*c.k[2], 0.3]])] * spins)
        yield name, ins, c, p


if __name__ == '__main__':
    for name, ins, c, p in cases():
        t0 = time.time()
        x = np.random.default_rng(2).random((2, c.n * c.dim)) * np.tile(c.box, c.n) * ins['params']['rs']
        f = state.build(ins)
        val = lambda p, x: f(p, x[None])[1][0]
        E, single = engine.Engine(ins, p, 'double'), engine.Engine(ins, p)
        la, sg, g, o = E.run(p, x, 2)
        e, la2, sg2, lap, g2 = E.energy(p, x)
        s1, l1 = f(p, x)
        p = engine.complete(p)
        num = {k: p[k] for k in E.names}
        rest = {k: v for k, v in p.items() if k not in num}
        dp = jax.jit(jax.vmap(jax.grad(lambda n, x: val({**rest, **n}, x)), (None, 0)))({k: jnp.asarray(v) for k, v in num.items()}, x)
        gx = jax.jit(jax.vmap(jax.grad(lambda x: val(p, x))))(x)
        rs = ins['params']['rs']
        lp = jax.jit(jax.vmap(lambda x: jnp.trace(jax.jacfwd(jax.grad(lambda x: val(p, x)))(x)) * rs**2))(x)
        rel = lambda a, b: float(np.abs(np.asarray(a) - np.asarray(b)).max() / (np.abs(np.asarray(b)).max() + 1e-300))
        print(f'{name}: value {np.abs(l1 - la).max():.1e} sign {np.abs(s1 - sg).max():.0f} gradient {rel(g, gx):.1e} numbers', ' '.join(f'{k} {rel(o[:, w], np.asarray(dp[k]).reshape(2, -1)):.0e}' for k, w in E.where.items() if w.stop > w.start), f'Laplacian {rel(lap, lp):.1e} ({lap[0]:.4f} {lp[0]:.4f}, in single precision {rel(single.energy(p, x)[3], lp):.0e}) {time.time() - t0:.0f} s', flush=True)
