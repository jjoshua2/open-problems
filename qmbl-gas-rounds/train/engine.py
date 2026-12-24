"""state.py compiled (engine.cpp): the same function for many walkers at once, with derivatives, moves and local energies. Positions in bohr.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import ctypes as C
import os
import subprocess
import sys

import numpy as np
from scipy.special import erfc

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from state import Cell

ptr = lambda a: None if a is None else a.ctypes.data_as(C.c_void_p)
f8 = lambda a: np.ascontiguousarray(a, float)
i4 = lambda a: np.ascontiguousarray(a, np.int32)


def library(dim, real='float'):
    src, lib = os.path.join(HERE, 'engine.cpp'), os.path.join(HERE, f'libgas{dim}{real[0]}.so')
    if not os.path.exists(lib) or os.path.getmtime(lib) < os.path.getmtime(src):
        flags = '-O3 -march=native -ffast-math -fopenmp -shared -fPIC'.split()
        subprocess.run(['g++', *flags, f'-DDIM={dim}', f'-DREAL={real}', src, '-o', lib + f'.{os.getpid()}'], check=True)
        os.replace(lib + f'.{os.getpid()}', lib)
    l = C.CDLL(lib)
    l.net_new.restype, l.net_sample.restype = C.c_void_p, C.c_double
    return l


def ewald(c):
    """Coulomb energy of n electrons in their background with the nearest copies only: erfc(kap rc) < 1e-12"""
    vol, kap = c.box.prod() / len(c.points), 5.1 / c.rc
    gmax = np.ceil(2 * kap * 5.1 * c.box / (2 * np.pi)).astype(int)
    g = np.stack(np.meshgrid(*[np.arange(-m, m + 1) for m in gmax], indexing='ij'), -1).reshape(-1, c.dim)
    g = g[np.abs(np.exp(2j * np.pi * g @ (c.points / c.box).T).sum(1)) > 1e-6]
    g = g[[tuple(v) > (0,) * c.dim for v in g.tolist()]]
    k = np.linalg.norm(2 * np.pi * g / c.box, axis=1)
    g, k = g[k < 2 * kap * 5.1], k[k < 2 * kap * 5.1]
    if c.dim == 3:
        gw, back = 4 * np.pi / vol * np.exp(-((k / (2 * kap)) ** 2)) / k**2, np.pi / (2 * vol * kap**2)
    else:
        gw, back = 2 * np.pi / vol * erfc(k / (2 * kap)) / k, np.sqrt(np.pi) / (vol * kap)
    nt = 40000
    h = (np.linalg.norm(c.box) + 1) / nt
    r = np.arange(nt + 1) * h
    e, d = erfc(kap * r), -2 * kap / np.sqrt(np.pi) * np.exp(-((kap * r) ** 2)) * h
    tab = np.stack([e[:-1], d[:-1], 3 * (e[1:] - e[:-1]) - 2 * d[:-1] - d[1:], 2 * (e[:-1] - e[1:]) + d[:-1] + d[1:]], 1)
    return kap, -c.n * kap / np.sqrt(np.pi) - back * c.n**2, gw, g, gmax, h, tab


def waves_of(p):
    """the shortest waves of the lattice, each with its sign for the down spins"""
    G = 2 * np.pi * np.linalg.inv(p['lattice']).T
    dim = len(G)
    m = np.stack(np.meshgrid(*[np.arange(-2, 3)] * dim, indexing='ij'), -1).reshape(-1, dim)
    m = m[[tuple(v) > (0,) * dim for v in m.tolist()]]
    g = m @ G
    k2 = (g**2).sum(1)
    use = k2 < 1.35 * k2.min()  # a stretched triangular lattice has three slightly different ones
    return np.concatenate([g, np.prod(np.where(m % 2 == 0, 1.0, p['down']), 1)[:, None]], 1)[use]


def complete(p):
    """zeros for the terms that an older state doesn't have"""
    S, G = len(p['top']), p['e0'].size
    if 'C0' not in p:
        p = {**p, **{f'{k}{r}': np.zeros((G, G)) for r in range(S) for k in 'CAL'}}
    if 'lattice' in p and 'order' not in p:
        p = {**p, 'order': waves_of(p)}
    if 'order' in p and 'star' not in p:
        p = {**p, 'star': np.zeros(len(p['order']), int)}
    if 'f' not in p:
        stars = int(p['star'].max()) + 1 if 'star' in p else 0
        p = {**p, 'f': np.zeros((S + 1, stars, 3)), 'm': np.zeros((S, stars, 3))}
    return p


class Engine:
    def __init__(s, instance, p, real='float'):
        q = instance['params']
        s.nup, s.n, s.rs = int(q['N_up']), int(q['N_up']) + int(q['N_dn']), float(q['rs'])
        c = s.cell = Cell(instance['lattice'], s.n)
        s.dim, s.lib, s.rounds = c.dim, library(c.dim, real), len(p['top'])
        p = complete(p)
        s.names = ['a', 'c', 'b', 'f', 'm'] + [f'{k}{r}' for r in range(s.rounds) for k in ('u', 'H', 'V', 'W', 'e', 'E', 'B', 'C', 'A', 'L')]  # the trained numbers, in this order
        shells, ch, K = len(p['c']), *p['u0'].shape
        gr, lr = p['e0'].size // ch, p['B0'].shape[0] // ch
        use = c.k2 <= c.shells[shells - 1] if shells else np.zeros(len(c.k2), bool)
        kw, ks = f8(c.k[use]), i4(np.searchsorted(c.shells, c.k2[use]))
        star = f8(c.k[c.k2 == c.shells[0]])
        width = 2 * c.dim / (len(star) * c.shells[0])
        site = f8(p['site']) if 'site' in p else np.zeros((1 + (s.nup < s.n), 0, c.dim))
        waves = [f8(w) for w in p['waves']] if 'waves' in p else [np.zeros((0, c.dim + 1))] * 2
        moves = 'lattice' in p
        lat = np.asarray(p['lattice'], float) if moves else np.eye(c.dim)
        kap, own, gw, gi, gmax, h, tab = ewald(c)
        order, pull = f8(p['order']) if 'order' in p else np.zeros((0, c.dim + 1)), f8(p['pull']) if 'pull' in p else [0.0, 1.0]
        ints = [s.n, s.nup, s.rounds, ch, K, int(p['first']), gr, lr, shells, len(c.points), len(kw), len(star) if site.shape[1] else 0, site.shape[1]]
        ints += [len(waves[0]), len(waves[-1]) if s.nup < s.n else 0, moves, len(gw), len(tab), len(order)]
        h0 = np.concatenate([np.ravel(p[f'h{r}']) for r in range(s.rounds)])
        s.keep = [i4(ints), f8([c.rc, s.rs, width, kap, own, h, *pull, float(p.get('reach', c.rc))]), f8(c.box), f8(c.points), kw, ks, star, site, waves[0], waves[-1], f8((2 * np.pi * np.linalg.inv(lat)).T), f8(lat / (2 * np.pi))]
        s.keep += [f8(p['down']) if moves else np.ones(c.dim), f8(h0), f8(p['top']), f8(gw), i4(gi), i4(gmax), f8(tab), order, i4(p.get('star', np.zeros(0)))]
        s.net = C.c_void_p(s.lib.net_new(*map(ptr, s.keep)))
        s.size = s.lib.net_size(s.net)
        n = np.cumsum([0] + [np.size(p[k]) for k in s.names])
        s.where = {k: slice(n[i], n[i + 1]) for i, k in enumerate(s.names)}
        assert n[-1] == s.size, (n[-1], s.size)

    def __del__(s):
        if getattr(s, 'net', None):
            s.lib.net_free(s.net)

    def flat(s, p):
        p = complete(p)
        return np.concatenate([np.ravel(p[k]) for k in s.names]).astype(float)

    def unflat(s, v, p):
        p = complete(p)
        return {**p, **{k: np.array(v[w]).reshape(np.shape(p[k])) for k, w in s.where.items()}}

    def run(s, p, x, level=0):
        """log|psi|, sign, gradient (level 1), derivatives over the numbers (level 2)"""
        x, v = f8(x), s.flat(p)
        n = len(x)
        la, sg = np.empty(n), np.empty(n)
        g, o = np.empty(x.shape) if level else None, np.empty((n, s.size)) if level > 1 else None
        s.lib.net_run(s.net, ptr(v), C.c_long(n), ptr(x), level, ptr(la), ptr(sg), ptr(g), ptr(o))
        return la, sg, g, o

    def energy(s, p, x):
        """local energy, log|psi|, sign, Laplacian and squared gradient of log|psi| in units of rs"""
        x, v = f8(x), s.flat(p)
        o = [np.empty(len(x)) for _ in range(5)]
        s.lib.net_energy(s.net, ptr(v), C.c_long(len(x)), ptr(x), *map(ptr, o))
        return o

    def means(s, p, x):
        """mean and spread of the scalar sums h of every round (without the h0 taken off)"""
        x, v, o = f8(x), s.flat(p), np.empty((2, s.rounds, p['e0'].size))
        s.lib.net_means(s.net, ptr(v), C.c_long(len(x)), ptr(x), ptr(o))
        return o[0], np.sqrt(np.maximum(o[1] - o[0] ** 2, 0))

    def sample(s, p, x, tau, moves, seed, drift=1, cap=None):
        """moves of all electrons with spread sqrt(tau) bohr; new positions, log|psi|, acceptance"""
        x, v = np.array(x, float, order='C'), s.flat(p)
        la = np.empty(len(x))
        a = s.lib.net_sample(s.net, ptr(v), C.c_long(len(x)), ptr(x), ptr(la), moves, C.c_double(tau), drift, C.c_double(cap or 0.5 * s.rs), C.c_uint64(int(seed)))
        return x, la, a
