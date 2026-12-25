"""python test_engine.py [name ...]: engine.cpp against automatic differentiation of state.py: value, sign, gradient, derivatives over the numbers, Laplacian"""
import sys
import time

import jax
import jax.numpy as jnp
import numpy as np

import engine  # finds state.py
import state


def numbers(c, rng, rounds, ch, K, shells, gr, lr, first, size=0.15):
    G, L = ch * gr, ch * lr
    p = {'t': rng.standard_normal(3), 'c': -0.3 * rng.random(shells), 'b': 0.1 * rng.standard_normal(shells), 'first': first, 'reach': 0.8 * c.rc, 'top': np.stack([[0.7, 0.5]] * rounds)}
    for s in range(rounds):
        p |= {f'u{s}': size * rng.standard_normal((ch, K)), f'h{s}': rng.random(G), f'H{s}': size * rng.standard_normal(G * (G + 1) // 2), f'V{s}': size * rng.standard_normal(G * (G + 1) // 2)}
        p |= {f'W{s}': size / 4 * rng.standard_normal(L * (L + 1) // 2), f'e{s}': size * rng.standard_normal(G), f'E{s}': size * rng.standard_normal((G, G)), f'B{s}': size / 3 * rng.standard_normal((L, G))}
        p |= {f'{k}{s}': size / 2 * rng.standard_normal((G, G)) for k in 'CAL'}
    return p


def mixed(c, rng, count):
    """orbitals made of three random waves each, of random energies"""
    k = c.k[rng.integers(0, 40, (count, 3))] * rng.choice([-1, 1], (count, 3, 1))
    return np.concatenate([k, 6 * rng.random((count, 3, 1)), rng.standard_normal((count, 3, 1)), 14 * rng.random((count, 3, 1)) * (rng.random((count, 3, 1)) < 0.8)], -1)


def cases():
    rng = np.random.default_rng(1)
    q = lambda l, u, d, rs: {'lattice': l, 'params': {'N_up': u, 'N_dn': d, 'rs': rs}}
    for name, ins, ch, extra, kw in [
        ('bcc 16 alike, crystal', q('bcc', 16, 0, 80), 1, 0, dict(rounds=3, K=5, shells=2, gr=3, lr=2, first=1)),
        ('sc 7+7, waves', q('sc', 7, 7, 5), 2, 7, dict(rounds=2, K=5, shells=1, gr=2, lr=1, first=0)),
        ('square 9+9, waves, one kind', q('square', 9, 9, 10), 1, 9, dict(rounds=3, K=6, shells=3, gr=3, lr=2, first=1)),
        ('triangular 12+12, crystal', q('triangular', 12, 12, 40), 2, 1, dict(rounds=2, K=6, shells=2, gr=2, lr=2, first=1)),
        ('bcc 16 alike, moves with the order around, its square', q('bcc', 16, 0, 80), 1, 0, dict(rounds=3, K=5, shells=2, gr=3, lr=2, first=1)),
        ('triangular 12+12, moves with the order around, from the second round on', q('triangular', 12, 12, 40), 2, 1, dict(rounds=3, K=6, shells=2, gr=2, lr=2, first=1)),
        ('bcc 9+7, moves with the order of the whole cell, its square', q('bcc', 9, 7, 80), 1, 0, dict(rounds=2, K=5, shells=2, gr=3, lr=2, first=1)),
        ('sc 1+7, moves with the order around, its square', q('sc', 1, 7, 30), 1, 0, dict(rounds=3, K=5, shells=2, gr=3, lr=2, first=1)),
        ('bcc 9+7 crystal, one determinant', q('bcc', 9, 7, 80), 1, 0, dict(rounds=2, K=5, shells=2, gr=3, lr=2, first=1)),
        ('fcc 14 alike, one round, no sums', q('fcc', 14, 0, 30), 1, 0, dict(rounds=1, K=5, shells=2, gr=0, lr=0, first=1)),
        ('fcc 9+5, waves', q('fcc', 9, 5, 5), 2, 9, dict(rounds=2, K=5, shells=3, gr=2, lr=1, first=1)),
        ('square 13 alike, second order', q('square', 13, 0, 5), 1, 13, dict(rounds=2, K=5, shells=2, gr=2, lr=1, first=1)),
        ('sc 7+7, waves, second order', q('sc', 7, 7, 5), 2, 7, dict(rounds=2, K=5, shells=1, gr=2, lr=1, first=0)),
        ('square 9+5, waves, second order, short', q('square', 9, 5, 5), 2, 9, dict(rounds=1, K=5, shells=2, gr=2, lr=1, first=1)),
        ('bcc 16 alike, crystal, second order', q('bcc', 16, 0, 80), 1, 0, dict(rounds=2, K=5, shells=2, gr=2, lr=2, first=1)),
        ('triangular 7+5 crystal, second order', q('triangular', 7, 5, 40), 2, 1, dict(rounds=1, K=5, shells=2, gr=2, lr=1, first=1)),
        ('bcc 9+7 crystal, one determinant, second order', q('bcc', 9, 7, 80), 1, 0, dict(rounds=1, K=5, shells=2, gr=2, lr=1, first=1)),
        ('square 5+5, total spin 0', q('square', 5, 5, 5), 1, 5, dict(rounds=2, K=5, shells=2, gr=2, lr=1, first=1)),
        ('sc 7+7, total spin 0, second order', q('sc', 7, 7, 5), 1, 7, dict(rounds=1, K=5, shells=2, gr=2, lr=1, first=1)),
        ('square 5+5, two kinds, spin forces, second order', q('square', 5, 5, 5), 2, 5, dict(rounds=1, K=5, shells=2, gr=2, lr=1, first=1)),
        ('square 9+9, total spin 0, second order', q('square', 9, 9, 5), 1, 9, dict(rounds=1, K=5, shells=2, gr=2, lr=1, first=1)),
    ]:
        c = state.Cell(ins['lattice'], ins['params']['N_up'] + ins['params']['N_dn'])
        p = numbers(c, rng, ch=ch, **kw)
        nup, ndn = ins['params']['N_up'], ins['params']['N_dn']
        spins, most = 1 + (ndn > 0), max(nup, ndn)
        p['wave'] = np.stack([mixed(c, rng, most) if extra < nup else engine.orbitals(c, most)] * spins)
        if 'one determinant' in name:  # of all electrons; other orbitals for the rows of the down electrons
            p |= {'joint': 1, 'wave': np.stack([mixed(c, rng, c.n) for _ in range(2)])}
        for w, count in zip(p['wave'], (nup, ndn) if 'joint' not in p else ()):
            w[count:] = 0
        if extra < nup:
            p['lattice'] = np.linalg.inv(c.k[: c.dim] if c.dim == 2 and ins['lattice'] != 'square' else np.eye(c.dim) * 2 * np.pi * 2 / c.box).T * 2 * np.pi
            p['down'] = np.array([1.0, -1.0, 1.0][: c.dim])
            p |= {'order': np.concatenate([c.k[3:8], np.array([[1.0], [-1.0], [1.0], [1.0], [-1.0]])], 1), 'ramp': np.array([[0.7, 0.4], [0.5, 0.3]]), 'star': np.array([0, 0, 1, 1, 1])}
            S = kw['rounds']
            p |= {'f': rng.standard_normal((S + 1, 2, 3)), 'm': 3 * rng.standard_normal((S, 2, 3))}
            p |= {k: v if k == 'wide' else 0.15 * rng.standard_normal(v.shape) for k, v in engine.seen(p, 2 if ch == 1 else 1, 0.7 * c.rc).items()}
            if 'order' in name:
                near = 0.0 if 'whole' in name else 0.75 * c.rc
                p |= {k: 0.04 * rng.standard_normal(v.shape) if k[0] == 'D' else v for k, v in engine.switched(p, 1 + ('square' in name), near, int('from the second' in name)).items()}
                p['mid'] = np.stack([0.1 + 0.1 * rng.random(S), 0.1 + 0.1 * rng.random(S)], 1)
        if 'waves' in name and spins == 2:
            p['cq'] = rng.standard_normal((3, 4))
            p |= {k: 0.2 * rng.standard_normal((2, len(p['c']))) for k in ('cs', 'bs')}
        if 'total spin 0' in name:
            p |= {'pure': 1, 'cq': rng.standard_normal((3, 4))}
            p |= {'tp': rng.standard_normal(9)} if 'second order' in name else {}  # with the pairs of total spin 1
        if 'spin forces' in name:
            p |= {'equal': 1, 'cq': rng.standard_normal((3, 4)), 'tp': rng.standard_normal(9)}
        if 'second order' in name:
            p['P2'] = 0.06 * rng.standard_normal((2, 4, 3))
            p |= {'far': 0.8 * c.rc} if 'short' in name else {}
        yield name, ins, c, p


if __name__ == '__main__':
    for name, ins, c, p in cases():
        if sys.argv[1:] and not any(k in name for k in sys.argv[1:]):
            continue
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
