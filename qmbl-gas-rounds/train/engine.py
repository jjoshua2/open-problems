"""state.py compiled (engine.cpp): the same function for many walkers at once, with derivatives, moves and local energies. Positions in bohr.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import ctypes as C
import itertools
import os
import subprocess
import sys

import numpy as np
from scipy.special import erfc

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from state import LIFT_B, LIFT_S, WINDOWS, Cell, filled, lift_table

ptr = lambda a: None if a is None else a.ctypes.data_as(C.c_void_p)
f8 = lambda a: np.ascontiguousarray(a, float)
i4 = lambda a: np.ascontiguousarray(a, np.int32)


def library(dim, real='float'):
    if real not in ('float', 'double'):
        raise ValueError(f'unknown precision {real!r}')
    # Never reuse either fast-math binary when only the Python flags changed.
    suffix = 'f-strict' if real == 'float' else 'd-strict'
    src, lib = os.path.join(HERE, 'engine.cpp'), os.path.join(HERE, f'libgas{dim}{suffix}.so')
    if not os.path.exists(lib) or os.path.getmtime(lib) < os.path.getmtime(src):
        # Fast math also broke log amplitudes and double kinetics on BCC.
        # Match the build tested against the packaged JAX state in both dimensions.
        opt = '-O3' if real == 'float' else '-O2'
        flags = [opt, '-march=native', '-fno-math-errno', '-fno-strict-aliasing',
                 '-fopenmp', '-shared', '-fPIC', '-fno-gnu-unique']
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
    """the shortest waves of the lattice, each with its sign for the down spins, and their stars: with both spins first those of the spins, then those of the charge"""
    G = 2 * np.pi * np.linalg.inv(p['lattice']).T
    dim = len(G)
    m = np.stack(np.meshgrid(*[np.arange(-3, 4)] * dim, indexing='ij'), -1).reshape(-1, dim)
    m = m[[tuple(v) > (0,) * dim for v in m.tolist()]]
    g, sign, out, star = m @ G, np.prod(np.where(m % 2 == 0, 1.0, p['down']), 1), [], []
    k2 = (g**2).sum(1)
    for s in (-1, 1):
        if (sign == s).any():
            use = (sign == s) & (k2 < 1.35 * k2[sign == s].min())  # a stretched triangular lattice has three slightly different ones
            out.append(np.concatenate([g, sign[:, None]], 1)[use])
            star += [len(out) - 1] * use.sum()
    return np.concatenate(out), np.array(star)


def orbitals(c, count, lattice=None, sites=None, extra=None, above=15.0):
    """The orbitals of one spin as sums of waves: array (orbital, wave, [q, phase, weight, energy above the lowest wave of this orbital]).
    Crystal: one for each class of waves that differ by reciprocal vectors of the lattice (vectors in rows, `sites` a point of it), so the lowest ones fill its first
    Brillouin zone; its waves up to the energy `above`. extra: [k, phase] of further plane waves. Without a lattice: `count` plane waves of lowest energy (`filled`)"""
    out = []
    if lattice is None:
        for q in np.concatenate([np.zeros((1, c.dim)), filled(c, count)]):
            out += [[[*q, 0.0, 1.0, 0.0]]] + ([[[*q, -np.pi / 2, 1.0, 0.0]]] if q.any() else [])
    else:
        q = np.concatenate([np.zeros((1, c.dim)), np.stack([c.k, -c.k], 1).reshape(-1, c.dim)])
        q = q[(q**2).sum(1) < above + 2.2 * (2 * np.pi) ** 2 / abs(np.linalg.det(lattice)) ** (2 / c.dim)]
        f = q @ lattice.T / (2 * np.pi)
        key = lambda v: tuple(u % 1 for u in np.round(v % 1, 6).tolist())
        classes = {}
        for v, g in zip(q, f):
            classes.setdefault(key(g), []).append(v)
        done = set()
        for k, v in sorted(classes.items(), key=lambda a: min((b**2).sum() for b in a[1])):
            if k in done:
                continue
            other = key(-np.array(k))
            done |= {k, other}
            v = np.array(v)
            e = (v**2).sum(1)
            v, e = v[e < e.min() + above], e[e < e.min() + above]
            e = np.where(e - e.min() < 1e-6, 0.0, e - e.min())
            own = k == other
            if own:  # -q is in the same class: one of each pair
                some = np.array([tuple(u) >= (0,) * c.dim for u in np.round(v, 6).tolist()])
                v, e = v[some], e[some]
            weight = np.where(v.any(1) & own, 2.0, 1.0)
            for phase in (0.0,) if own else (0.0, -np.pi / 2):
                out.append([[*u, phase - (u @ sites if sites is not None else 0.0), w, y] for u, w, y in zip(v, weight, e)])
    out += [[[*w, 1.0, 0.0]] for w in (extra if extra is not None else [])]
    assert len(out) == count, (len(out), count)
    most = max(map(len, out))
    return np.array([w + [[0.0] * (c.dim + 3)] * (most - len(w)) for w in out])


def shares(f, x=np.linspace(0, 15, 61)):
    """the numbers t of the state for which the share of a wave of energy x in its orbital is closest to f(x)"""
    e = np.exp(-x[:, None] / np.array([6.0, 3.0, 1.5, 0.75]))
    A = e[:, :3] - e[:, 3:]
    return np.linalg.solve(A.T @ A + 1e-4 * np.eye(3), A.T @ (f(x) - e[:, 3]))


def entries(wave):
    """the same as a list sorted by wave: waves q, one of each pair q, -q, and rows [wave, orbital, factor of its cos, of its sin, energy]"""
    dim = wave.shape[-1] - 3
    index, rows = {}, []
    for j, w in enumerate(np.asarray(wave)):
        for *q, phase, weight, x in w[w[:, dim + 1] != 0].tolist():
            sign = 1 if tuple(np.round(q, 7).tolist()) >= (0,) * dim else -1
            q = tuple(np.round(np.array(q) * sign, 12).tolist())
            i = index.setdefault(tuple(np.round(q, 7)), (len(index), q))[0]
            c, s = weight * np.cos(phase), -weight * sign * np.sin(phase)
            rows.append([i, j, c if abs(c) > 1e-13 else 0.0, s if abs(s) > 1e-13 else 0.0, x])
    return np.array([q for _, q in sorted(index.values())]).reshape(-1, dim), np.array(sorted(rows))


def complete(p):
    """zeros for the terms that an older state doesn't have"""
    S, G = len(p['top']), p['e0'].size
    if 'C0' not in p:
        p = {**p, **{f'{k}{r}': np.zeros((G, G)) for r in range(S) for k in 'CAL'}}
    if 'lattice' in p and 'order' not in p:
        p = {**p, **dict(zip(('order', 'star'), waves_of(p)))}
    if 'f' not in p:
        p = {'star': np.zeros(len(p.get('order', [])), int), **p}  # older states: one star
        stars = int(p['star'].max()) + 1 if len(p['star']) else 0
        p = {**p, 'f': np.zeros((S + 1, stars, 3)), 'm': np.zeros((S, stars, 3))}
    if 'q0' not in p:
        p = {**p, **seen(p, 0)}
    if 'cs' not in p:
        p = {**p, 'cs': np.zeros((2, 0)), 'bs': np.zeros((2, 0))}
    if 'cq' not in p:
        p = {**p, 'cq': np.zeros((0, len(LIFT_S)))}
    if 'D0' not in p:
        p = {**p, **switched(p, 0)}
    if 'P2' not in p:
        p = {**p, 'P2': np.zeros((0, 4, 3))}
    if 'tp' not in p:
        p = {**p, 'tp': np.zeros(0)}
    return p


def switched(p, powers=2, span=0.0, first=0):
    """zeros for what the numbers of the moves gain with the order around each electron (within `span`; 0: of the whole cell) and with its square, from round `first` on"""
    size = sum(p[f'{k}0'].size for k in 'eEBCAL')
    return {'span': np.array(float(span)), 'mid': np.tile([0.5, 0.1], (len(p['top']), 1)), **{f'D{r}': np.zeros((powers * (r >= first), size)) for r in range(len(p['top']))}}


def seen(p, stars, wide=1.0):
    """zeros for the terms with the lattice as each electron sees it around itself, for the first `stars` stars of its waves; their windows end at `wide`"""
    G, M = p['e0'].size, stars * WINDOWS
    size = dict(q=M, J=M, N=M * (M + 1) // 2, O=(M, G), x=M, X=(M, G + M), Y=(G, M))
    return {'wide': np.array(float(wide)), **{f'{k}{r}': np.zeros(v) for r in range(len(p['top'])) for k, v in size.items()}}


class Engine:
    def __init__(s, instance, p, real=None):
        # The second-order liquid can have large float cancellation even
        # with conservative flags. Explicit precision still works for probes.
        if real is None:
            real = 'double' if 'P2' in p and np.size(p['P2']) else 'float'
        q, s.instance = instance['params'], instance
        s.nup, s.n, s.rs = int(q['N_up']), int(q['N_up']) + int(q['N_dn']), float(q['rs'])
        c = s.cell = Cell(instance['lattice'], s.n)
        s.dim, s.lib, s.rounds = c.dim, library(c.dim, real), len(p['top'])
        p = complete(p)
        s.names = ['t', 'c', 'b', 'cs', 'bs', 'f', 'm', 'cq'] + [f'{k}{r}' for r in range(s.rounds) for k in ('u', 'H', 'V', 'W', 'e', 'E', 'B', 'C', 'A', 'L', 'J', 'N', 'O', 'x', 'X', 'Y')]
        s.names += [f'D{r}' for r in range(s.rounds)] + ['P2', 'tp']  # the trained numbers, in this order
        shells, ch, K = len(p['c']), *p['u0'].shape
        gr, lr = p['e0'].size // ch, p['B0'].shape[0] // ch
        use = c.k2 <= c.shells[shells - 1] if shells else np.zeros(len(c.k2), bool)
        kw, ks = f8(c.k[use]), i4(np.searchsorted(c.shells, c.k2[use]))
        joint = 'joint' in p
        orb = [entries(w[: s.n if joint else k]) for w, k in zip(p['wave'], (s.nup, s.n - s.nup)) if k]
        orb.append((np.zeros((0, c.dim)), np.zeros((0, 5))))
        moves = 'lattice' in p
        lat = np.asarray(p['lattice'], float) if moves else np.eye(c.dim)
        kap, own, gw, gi, gmax, h, tab = ewald(c)
        order = f8(p['order']) if 'order' in p else np.zeros((0, c.dim + 1))
        ramp = np.zeros((4, 2))  # MS stars of engine.cpp
        if 'ramp' in p:
            ramp[: len(p['ramp'])] = p['ramp']
        ints = [s.n, s.nup, s.rounds, ch, K, int(p['first']), gr, lr, shells, len(c.points), len(kw), moves, len(gw), len(tab), len(order), len(orb[0][0]), len(orb[0][1]), len(orb[1][0]), len(orb[1][1]), p['q0'].size // WINDOWS]
        lifts = []
        if p['cq'].size:
            t, Q = lift_table(instance['lattice'], s.nup, s.n - s.nup, 'pure' in p or 'equal' in p)
            assert all(np.allclose(w, orbitals(c, len(w))) for w in (p['wave'][0][: s.nup], p['wave'][1][: s.n - s.nup])), 'lifts need plane waves'
            for w in t:
                lifts += [f8(w['K']), i4(np.stack([w['a'], w['i'], w['q'], w['s']], 1)), f8(np.exp(-w['d'][:, None] * np.array(LIFT_B)))]
            ints += [len(Q)] + [len(v) for w in t for v in (w['K'], w['a'])]
            lifts.append(f8(np.exp(-np.outer(LIFT_S, (Q**2).sum(1))) * 2 * len(c.points) / c.box.prod()))
        else:
            ints, lifts = ints + [0] * 5, [np.zeros(0)] * 7
        ints += [len(p[f'D{r}']) for r in range(s.rounds)]
        ints.append(p['cs'].shape[1])
        assert p['cs'].shape[1] in (0, shells) and p['bs'].shape == p['cs'].shape
        h0 = np.concatenate([np.ravel(p[f'h{r}']) for r in range(s.rounds)])
        s.keep = [i4(ints), f8([c.rc, s.rs, kap, own, h, float(p.get('reach', c.rc)), float(p['wide']), float(p['span']), *ramp.ravel()]), f8(c.box), f8(c.points), kw, ks, *map(f8, (*orb[0], *orb[1])), f8((2 * np.pi * np.linalg.inv(lat)).T), f8(lat / (2 * np.pi))]
        s.keep += [f8(p['down']) if moves else np.ones(c.dim), f8(h0), f8(p['top']), f8(gw), i4(gi), i4(gmax), f8(tab), order, i4(p.get('star', np.zeros(0))), f8(np.concatenate([np.ravel(p[f'q{r}']) for r in range(s.rounds)])), *lifts, f8(p['mid'])]
        s.net = C.c_void_p(s.lib.net_new(*map(ptr, s.keep)))
        s.lib.net_joint(s.net, int(joint))
        if 'pure' in p:  # one state of total spin 0
            assert ch == 1 and not p['cs'].size, 'pure: one kind of partners, no waves of the spin density'
        if 'pure' in p or 'equal' in p:  # also two lifts of equal spin, with exchange
            assert p['cq'].size and not joint and s.n == 2 * s.nup, 'pure, equal: closed shells of both spins'
            low = [np.concatenate([np.zeros((1, c.dim)), w['h'], -w['h']]) for w in t]
            s.lib.net_pure(s.net, int('pure' in p), *(ptr(f8(v)) for v in [LIFT_S] + [w['s'][:, None] * (w['K'][w['a']] + k[w['i']]) / 2 for w, k in zip(t, low)]))
        if p['P2'].size:  # second-order terms; the first wave of an orbital is a filled one
            assert p['P2'].shape == (2, 4, 3)
            low = [np.asarray(w)[: s.n if joint else k, 0, : c.dim] for w, k in zip(p['wave'], (s.nup, s.n - s.nup)) if k]
            s.lib.net_second(s.net, C.c_double(float(p.get('far', c.rc))), ptr(f8([q.T @ q / len(q) for q in (low[0], low[-1])])))
        if p['tp'].size:  # pairs of total spin 1
            assert p['cq'].size and p['P2'].size and p['tp'].size > 2 and not joint and s.n == 2 * s.nup, 'tp: closed shells of both spins, with lifts and second-order terms'
            s.lib.net_triplets(s.net, p['tp'].size)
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
        """mean and spread of the scalar sums of every round, h and those over the lattice (without h0 and q0 taken off)"""
        p = complete(p)
        x, v, o = f8(x), s.flat(p), np.empty((2, s.rounds, p['e0'].size + p['q0'].size))
        s.lib.net_means(s.net, ptr(v), C.c_long(len(x)), ptr(x), ptr(o))
        return o[0], np.sqrt(np.maximum(o[1] - o[0] ** 2, 0))

    def order(s, p, x):
        """mean and spread of the order around each electron in every round (for `mid`)"""
        x, v, o = f8(x), s.flat(p), np.empty((s.rounds, 2))
        s.lib.net_order(s.net, ptr(v), C.c_long(len(x)), ptr(x), ptr(o))
        return o[:, 0], np.sqrt(np.maximum(o[:, 1] - o[:, 0] ** 2, 0))

    def sample(s, p, x, tau, moves, seed, drift=1, cap=None, guide=0.0):
        """moves of all electrons with spread sqrt(tau) bohr, distribution psi^2 (1 + guide |grad log psi|^2); new positions, log|psi|, acceptance"""
        x, v = np.array(x, float, order='C'), s.flat(p)
        la = np.empty(len(x))
        a = s.lib.net_sample(s.net, ptr(v), C.c_long(len(x)), ptr(x), ptr(la), moves, C.c_double(tau), drift, C.c_double(cap or 0.5 * s.rs), C.c_uint64(int(seed)), C.c_double(guide))
        return x, la, a
