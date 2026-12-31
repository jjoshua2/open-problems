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
            + (['h0', 'h2', 'g0', 'g2'] if 'h0' in p else [])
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
        if 'h0' in p:
            s.lib.net_like(s.net)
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


class SpinZero:
    """psi0 = (1 - c S^2) psi of a state with N_up = N_dn from the compiled engine of psi: sum_k a_k psi(P_k x), P_0 = 1, the others exchange an up with a down electron. H commutes with them, so with
    p_k = a_k psi(P_k x) / psi0(x): E_L[psi0] = sum_k p_k E_L[psi](P_k x) and grad ln|psi0| = sum_k p_k (grad ln|psi|)(P_k x), places changed back.
    exact: an engine in double precision for the energies, if E has single precision: an exchange can put two electrons of equal spin close together, where single precision fails"""

    def __init__(s, E, c, bunch=64, exact=None):
        s.E, s.exact, s.bunch, s.n, s.nup = E, exact or E, bunch, E.c.n, E.c.nup
        assert 2 * s.nup == s.n
        i, j = [v.ravel() for v in np.meshgrid(np.arange(s.nup), np.arange(s.nup, s.n), indexing='ij')]
        k = 1 + np.arange(len(i))
        s.order = np.tile(np.arange(s.n), (1 + len(i), 1))
        s.order[k, i], s.order[k, j] = j, i
        s.a = np.where(np.arange(len(s.order)) == 0, 1 - c * s.nup, c)

    def places(s, x):
        return np.asarray(x).reshape(-1, s.n, 2)[:, s.order].reshape(-1, 2 * s.n)

    def shares(s, l, sg):
        l, sg = l.reshape(-1, len(s.a)), sg.reshape(-1, len(s.a))
        top = l.max(1, keepdims=True)
        q = s.a * sg * np.exp(l - top)
        r = q.sum(1)
        return top[:, 0] + np.log(abs(r)), np.sign(r), q / r[:, None]

    def run(s, p, x, level=0):
        o = [s.shares(*s.E.run(p, s.places(x[i : i + s.bunch]), 0)[:2])[:2] for i in range(0, len(x), s.bunch)]
        return [np.concatenate(v) for v in zip(*o)]

    def energy(s, p, x):
        out = []
        for i in range(0, len(x), s.bunch):
            y = s.places(x[i : i + s.bunch])
            m = len(y) // len(s.a)
            l, sg, g = s.exact.run(p, y, 1)[:3]
            l, sg, q = s.shares(l, sg)
            e = s.exact.energy(p, y)
            g = np.take_along_axis(g.reshape(m, len(s.a), s.n, 2), np.broadcast_to(s.order[None, :, :, None], (m, len(s.a), s.n, 2)), 2)  # an exchange is its own inverse
            g = np.einsum('wk,wkia->wia', q, g)
            e0 = (q * (v := e[0].reshape(m, -1))).sum(1)
            pot = v[:, 0] - (e[3] + e[4]).reshape(m, -1)[:, 0]
            g2 = -0.5 * (g**2).sum((1, 2))
            out.append(np.stack([e0, l, sg, e0 - pot - g2, g2]))
        return np.concatenate(out, 1)
