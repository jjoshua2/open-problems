"""python moves_check.py [name ...]: moves of the GPU code against those of the compiled engine (GAS_ROUNDS) with the same random numbers, in the small cells of test_engine.py, double precision: every
walker must end at the same place. The random numbers of the engine (mt19937_64 and the normal distribution of libstdc++) are made here once more.
python moves_check.py STATE.npz [moves] [walkers]: with random numbers of their own, single precision: the same walkers at the start, the same time step; acceptance and the means of log|psi| and of
the potential energy afterwards. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import math
import os
import sys

sys.path.append(os.path.join(os.environ.get('GAS_ROUNDS', '../qmbl-gas-rounds'), 'train'))
import jax
import jax.numpy as jnp
import numpy as np

from devices import Crowd
from engine import Engine
from gas import Gas
from helpers import load


def words(seed):
    """mt19937_64"""
    full, m = 2**64 - 1, [seed % 2**64]
    for i in range(1, 312):
        m.append((6364136223846793005 * (m[-1] ^ (m[-1] >> 62)) + i) & full)
    while True:
        for i in range(312):
            x = (m[i] & 0xFFFFFFFF80000000) | (m[(i + 1) % 312] & 0x7FFFFFFF)
            m[i] = m[(i + 156) % 312] ^ (x >> 1) ^ (0xB5026F5AA96619E9 if x & 1 else 0)
        for x in list(m):
            x ^= (x >> 29) & 0x5555555555555555
            x ^= (x << 17) & 0x71D67FFFEDA60000
            x ^= (x << 37) & 0xFFF7EEE000000000
            yield (x ^ (x >> 43)) / 2**64


def numbers(seed, walkers, moves, size):
    """the random numbers of net_sample in engine.cpp: normal (walker, move, size) and uniform (walker, move)"""
    Z, U = np.empty((walkers, moves, size)), np.empty((walkers, moves))
    for i in range(walkers):
        r, kept = words(seed * 1000003 + i), []

        def normal():
            if kept:
                return kept.pop()
            while True:
                x, y = 2 * next(r) - 1, 2 * next(r) - 1
                q = x * x + y * y
                if 0 < q <= 1:
                    f = math.sqrt(-2 * math.log(q) / q)
                    kept.append(x * f)
                    return y * f

        for m in range(moves):
            Z[i, m] = [normal() for _ in range(size)]
            U[i, m] = next(r)
    return Z, U


def same(names, walkers=3, moves=12):
    import test_engine

    for name, inst, c, p in test_engine.cases():
        if names and not any(k in name for k in names):
            continue
        E, g, rs = Engine(inst, p, 'double'), Gas(inst, p, 'float64', 'float64'), inst['params']['rs']
        x = np.random.default_rng(5).random((walkers, c.n * c.dim)) * np.tile(c.box, c.n) * rs
        Z, U = numbers(7, walkers, moves, c.n * c.dim)
        num, start = g.numbers(p), jnp.asarray(x.reshape(walkers, c.n, c.dim) / rs)
        for drift in (1, 0):
            tau = (0.02 if drift else 0.002) * rs**2  # so that a part of the moves is refused
            a, la, acc = E.sample(p, x, tau, moves, 7, drift=drift)
            f = jax.jit(jax.vmap(lambda x, z, u: g.walk(num, x, None, tau / rs**2, moves, bool(drift), given=(z, u))))
            b, lb, _, ok, _ = f(start, jnp.asarray(Z.reshape(walkers, moves, c.n, c.dim)), jnp.asarray(U))
            d = a.reshape(walkers, c.n, c.dim) / rs - np.asarray(b)
            d -= c.box * np.round(d / c.box)
            print(f'{name}, {"along the drift" if drift else "plain"}, {moves} moves of {walkers} walkers: accepted {acc:.3f} and {float(ok.mean()):.3f}, places differ by {np.abs(d).max():.1e} rs, log|psi| by {np.abs(la - np.asarray(lb)).max():.1e}', flush=True)


def own(state, moves=100, N=2048):
    s, inst, p = load(state)
    E, g = Engine(inst, p, 'double'), Gas(inst, p, 'float32', 'float64')
    C, num, rs, n, tau = Crowd(g, 128, 32), g.numbers(p), g.rs, g.n, float(s['tau'])

    def show(name, x, ac):
        e = E.energy(p, x)
        v = e[1], (e[0] + 0.5 * (e[3] + e[4]) / rs**2) / n * 1e6
        print(f'{name}: acceptance {ac:.4f}, log|psi| %.3f +- %.3f, potential energy %.2f +- %.2f uHa per electron' % tuple(b for a in v for b in (a.mean(), a.std() / N**0.5)), flush=True)
        return v

    x, _, ac = E.sample(p, np.resize(s['x'], (N, s['x'].shape[1])), tau, 200, 1)
    show('start', x, ac)
    for drift, t in ((1, tau), (0, tau / 6)):
        name = 'moves along the drift' if drift else 'plain moves'
        y, _, ac = E.sample(p, x, t, moves, 77, drift=drift)
        a = show(name + ', engine', y, ac)
        y, _, ac = C.walk(num, C.place(x / rs), 78, t / rs**2, moves, bool(drift))
        b = show(name + ', GPU code', np.asarray(y, float).reshape(N, -1) * rs, ac)
        print('   differences in units of their error: log|psi| %.1f, potential energy %.1f' % tuple((u.mean() - v.mean()) / ((u.var() + v.var()) / N) ** 0.5 for u, v in zip(a, b)), flush=True)


if __name__ == '__main__':
    if sys.argv[1:] and sys.argv[1].endswith('.npz'):
        own(sys.argv[1], *map(int, sys.argv[2:4]))
    else:
        same(sys.argv[1:])
