"""The compiled engine (engine.cpp) from Python: e = Engine(cfg, params); e.value(x), e.gradient(x), e.numbers(x, keys), e.sample(x, tau, steps, seed)"""

import ctypes as C
import os
import subprocess

os.environ.setdefault('OMP_WAIT_POLICY', 'passive')  # idle threads leave the processor to others
import numpy as np
from scipy.special import erfc

from model import closed_shell, lift_table, shells
from state import LAW_B, LAW_S, law_table, moving

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = [os.path.join(HERE, f) for f in ('engine.cpp', 'wave.hpp', 'energy.hpp', 'bracket.hpp')]
ptr = lambda a: a.ctypes.data_as(C.c_void_p)


def library(real):
    """compiled for local energies in float or double"""
    so = os.path.join(HERE, f'libengine_{real}.so')
    if not os.path.exists(so) or os.path.getmtime(so) < max(map(os.path.getmtime, SRC)):
        flags = f'-O3 -march=native -mprefer-vector-width=512 -ffast-math -fopenmp -shared -fPIC -std=c++17 -DREAL={real}'.split()
        new = f'{so}.{os.getpid()}'
        subprocess.run(['g++', *flags, SRC[0], '-o', new, '-lmvec', '-lm'], check=True)
        os.replace(new, so)
    lib = C.CDLL(so)
    lib.net_new.restype = C.c_void_p
    lib.net_sample.restype = C.c_double
    return lib


def ewald(L):
    """Ewald sum of 1/r in a square of side L: splitting, constants, half of the waves and their weights"""
    a = 2.6 * 1.9 / L
    m = np.stack(np.meshgrid(np.arange(-14, 15), np.arange(-14, 15), indexing='ij'), -1).reshape(-1, 2)
    g, r = 2 * np.pi / L * m, np.linalg.norm(m, axis=1) * L
    k, some = np.linalg.norm(g, axis=1), m.any(1)
    w = np.zeros(len(g))
    w[some] = 2 * np.pi / L**2 * erfc(k[some] / (2 * a)) / k[some]
    zero = 2 * np.sqrt(np.pi) / (a * L**2)
    madelung = (erfc(a * r[some]) / r[some]).sum() - 2 * a / np.sqrt(np.pi) + w.sum() - zero
    half = (w > 1e-16) & ((m[:, 0] > 0) | ((m[:, 0] == 0) & (m[:, 1] > 0)))
    return np.array([a, zero, madelung]), g[half].copy(), 2 * w[half]


class Engine:
    def __init__(s, c, p, real='float'):
        s.lib, s.dt, L = library(real), {'float': np.float32, 'double': float}[real], c.L
        G, gi = shells(L, c.npw)
        g = 2 * np.pi / L
        whole = lambda k: np.ascontiguousarray(np.round(np.asarray(k) / g), dtype=np.int32).reshape(-1, 2)
        s.c, s.pair, s.spin, s.ncl = c, 'f0' in p, 'sw' in p, np.size(p['cl']) if 'cl' in p else 0
        nc = s.ncl if s.pair else -1
        s.names = (
            ['u', 'pw', 'pwb']
            + (['sw', 'swb'] if s.spin else [])
            + (['f0', 'f2', 'e0', 'e2'] if s.pair else [])
            + (['cl'] if s.ncl else [])
            + (['cq'] if 'cq' in p else [])
            + (['gk'] if 'gk' in p else [])
        )
        for l in range(c.layers):
            s.names += ([f'u{l}'] if l else []) + [f'{k}{l}' for k in 'ws wv wt eta P Q Pt Qt X1 X2 X3 W b uh cv ct'.split()]
        K, mem, first = (np.zeros((0, 2), np.int32),) * 2, np.zeros((0, 4), np.int32), np.zeros(1, np.int32)
        if s.ncl:
            t = lift_table(c.nup, c.n - c.nup, s.ncl)
            o = np.argsort(t['c'], kind='stable')
            K = [np.ascontiguousarray(v, np.int32) for v in t['K']]
            mem = np.ascontiguousarray(np.stack([t[k][o] for k in 'akbl'], 1), np.int32)
            first = np.ascontiguousarray(np.searchsorted(t['c'][o], np.arange(s.ncl + 1)), np.int32)
        if 'cq' in p:  # the law of all lifts brings more empty waves
            law, Q = law_table(c.nup, c.n - c.nup)
            both = [np.unique(np.concatenate([a, w['K']]), axis=0, return_inverse=True) for a, w in zip(K, law)]
            old = [i.ravel()[: len(a)] for a, (_, i) in zip(K, both)]
            new = [i.ravel()[len(a) :][w['a']] for a, (_, i), w in zip(K, both, law)]
            K = [np.ascontiguousarray(b, np.int32) for b, _ in both]
            if s.ncl:
                mem[:, 0], mem[:, 2] = old[0][mem[:, 0]], old[1][mem[:, 2]]
        dims = np.array([c.n, c.nup, c.K, c.As, c.Av, c.At, c.Mv, c.Mt, c.Mx, c.H, c.layers, c.npw, nc, s.spin, len(G)], np.int32)
        occ = [whole(closed_shell(m, L)) if m else np.zeros((0, 2), np.int32) for m in (c.nup, c.n - c.nup)]
        s.keep = [dims, np.ascontiguousarray(G, float), np.ascontiguousarray(gi, np.int32), *occ, *K, mem, first]
        k = [ptr(a) for a in s.keep]
        s.net = C.c_void_p(s.lib.net_new(k[0], C.c_double(L), C.c_double(c.rs), k[1], k[2], k[3], k[4], len(K[0]), k[5], len(K[1]), k[6], len(mem), k[7], k[8]))
        if 'cq' in p:
            u = 4 * np.pi / c.n
            e = np.ascontiguousarray(np.concatenate([np.stack([a, w['k'], w['q'], w['s']], 1) for a, w in zip(new, law)]), np.int32)
            w = np.ascontiguousarray(np.exp(-u * np.outer(np.concatenate([w['d'] for w in law]), LAW_B)))
            lq = np.ascontiguousarray(np.exp(-u * np.outer(LAW_S, (Q**2).sum(1))) * 2 / (np.pi * c.n))
            nr = np.array([len(a) for a in new], np.int32)
            s.lib.net_law(s.net, len(LAW_B), len(LAW_S), len(Q), ptr(nr), ptr(e), ptr(w), ptr(lq))
        if 'gk' in p:
            z = np.asarray(p['site']).reshape(-1, np.shape(p['site'])[-2], 2)
            move = (*moving(p['lattice']), p.get('wave_down', np.ones(2))) if 'lattice' in p else ()
            e = p['extra'] * np.array([2 * np.pi / L, 2 * np.pi / L, 1]) if 'extra' in p else None
            f = [None if a is None else np.ascontiguousarray(a, float) for a in (z, p.get('mix'), e, *move)]
            no, ne = np.shape(p['mix'])[-1] if 'mix' in p else 0, np.shape(p['extra'])[-2] if 'extra' in p else 0
            f = [None if a is None else ptr(a) for a in f] + [None] * (3 - len(move))
            s.lib.net_crystal(s.net, len(z), z.shape[1], f[0], no, f[1], ne, *f[2:])
        s.shape = {k: np.shape(p[k]) for k in s.names}
        e = np.cumsum([0] + [int(np.prod(s.shape[k])) for k in s.names])
        s.where = {k: (e[i], e[i + 1]) for i, k in enumerate(s.names)}
        s.size = s.lib.net_size(s.net)
        assert s.size == e[-1], (s.size, e[-1])
        s.ewald = ewald(L * c.rs)

    def flat(s, p, dt=None):
        return np.concatenate([np.asarray(p[k], dt or s.dt).ravel() for k in s.names])

    def run(s, p, x, level):
        x = np.ascontiguousarray(x, float)
        n, D = x.shape
        out = [np.empty(n), np.empty(n), np.empty((n, D)) if level else None, np.empty((n, s.size), s.dt) if level > 1 else None]
        s.lib.net_run(s.net, ptr(s.flat(p)), C.c_long(n), ptr(x), level, *[None if a is None else ptr(a) for a in out])
        return out

    def value(s, p, x):
        return s.run(p, x, 0)[0]

    def numbers(s, p, x, keys):
        """derivatives of log|psi| over the numbers, in the order of keys"""
        o = s.run(p, x, 2)[3]
        return o[:, np.concatenate([np.arange(*s.where[k]) for k in keys])]

    def sample(s, p, x, tau, steps, cap2, seed, guide=0.0):
        """moves with the distribution |psi|^2 (1 + guide |grad ln|psi||^2)"""
        x = np.array(x, float, order='C')
        a = s.lib.net_sample(
            s.net, ptr(s.flat(p)), C.c_long(len(x)), ptr(x), C.c_double(tau), int(steps), C.c_double(cap2), C.c_uint64(int(seed)), C.c_double(guide)
        )
        return x, a

    def energy(s, p, x):
        """local energy, log|psi|, sign and the two parts of the kinetic energy, in Ha per cell"""
        x = np.ascontiguousarray(x, float)
        a, g, w = s.ewald
        o = np.empty((len(x), 5))
        s.lib.net_energy(s.net, ptr(s.flat(p, float)), C.c_long(len(x)), ptr(x), ptr(a), len(w), ptr(g), ptr(w), ptr(o))
        return o.T
