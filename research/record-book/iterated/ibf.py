"""The state of N-09 (repeated backflow with three-electron features, 2D electron gas, square cell) as a function of the electrons' positions:
log|psi|, sign, gradient and local energy. The work is done by ibf.cpp, which is compiled on first use.

    S = State('params.npz', nup, ndn, rs)
    log, sign, gradient, energy = S(x)                      x: walkers x 2n, in bohr; energy in Hartree

params.npz: the parameters of that branch (https://github.com/jjoshua2/open-problems/tree/claude-n09-heg2d-58-rs5-20261223,
qmbl-heg2d-iterated-backflow/<cell>/params.npz). Against the JAX state on 32 samples: gradient within 2e-6, energy within 2e-6 Ha per cell.
About 9 ms per sample and virtual core for 58 electrons with all four busy, where the JAX version takes 37."""
import ctypes
import os
import re
import subprocess

import numpy as np
from scipy.special import erfc

HERE = os.path.dirname(os.path.abspath(__file__))
SO = os.path.join(HERE, 'libibf.so')
if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(os.path.join(HERE, 'ibf.cpp')):
    subprocess.run(['g++', '-O3', '-march=native', '-mprefer-vector-width=512', '-ffast-math', '-fopenmp', '-shared', '-fPIC', '-o', SO, os.path.join(HERE, 'ibf.cpp')], check=True)
lib = ctypes.CDLL(SO)


def lattice(kmax=9):
    m = np.stack(np.meshgrid(np.arange(-kmax, kmax + 1), np.arange(-kmax, kmax + 1), indexing='ij'), -1).reshape(-1, 2)
    return m, (m ** 2).sum(1), (m[:, 0] > 0) | ((m[:, 0] == 0) & (m[:, 1] > 0))


def orbitals(ns, L):
    """half of the ns lowest plane waves without the constant; ns must close a shell"""
    m, m2, half = lattice()
    top = np.sort(m2)
    assert ns < 2 or top[ns] > top[ns - 1], 'open shell'
    keep = np.argsort(m2, kind='stable')[:ns]
    return 2 * np.pi / L * m[keep][half[keep]].astype(float)


def waves(L, nshell):
    m, m2, half = lattice()
    s = np.searchsorted(np.unique(m2), m2) - 1
    keep = [i for k in range(nshell) for i in np.flatnonzero((s == k) & half)]
    return 2 * np.pi / L * m[keep].astype(float), s[keep]


class State:
    def __init__(self, path, nup=29, ndn=29, rs=5.):
        q = {k: np.asarray(v, float) for k, v in np.load(path).items()}
        self.n, self.rs = nup + ndn, rs
        layers = sum(bool(re.fullmatch(r'ws\d', k)) for k in q)
        L = float(np.sqrt(np.pi * self.n))                          # in units of rs
        self.L = L * rs
        G, shell = waves(L, q['pw'].size)
        p = []
        for l in range(layers):
            u = q['u' if l == 0 else 'u%d' % l] * .5
            p += [np.concatenate([q['ws%d' % l], u[..., None], q['wv%d' % l], q['eta%d' % l][..., None], q['wt%d' % l]], -1)]
            p += [q[k + str(l)] for k in ('P', 'Q', 'Pt', 'Qt', 'X1', 'X2', 'X3', 'W', 'b', 'uh', 'cv', 'ct')]
        p += [q['pw'][shell] / self.n, q['pwb'][shell] / self.n]
        dims = np.array([self.n, nup, q['u'].shape[1], *(q[k].shape[2] for k in ('ws0', 'wv0', 'wt0')), *(q[k].shape[0] for k in ('P0', 'Pt0', 'X10')), q['b0'].size, layers, len(G)], np.int32)
        a = 2.6 * 1.9 / self.L                                      # Ewald sum of 1/r in two dimensions
        m, _, half = lattice(14)
        g = 2 * np.pi / self.L * m
        gn, r0 = np.linalg.norm(g, axis=1), np.linalg.norm(m, axis=1) * self.L
        ok = gn > 0
        w = np.zeros(len(g))
        w[ok] = 2 * np.pi / self.L ** 2 * erfc(gn[ok] / (2 * a)) / gn[ok]
        zero = 2 * np.sqrt(np.pi) / (a * self.L ** 2)
        madelung = (erfc(a * r0[ok]) / r0[ok]).sum() - 2 * a / np.sqrt(np.pi) + w.sum() - zero
        h = (w > 1e-16) & half
        arrays = [np.ascontiguousarray(v, float) for v in (np.concatenate([v.ravel() for v in p]), G, orbitals(nup, L), orbitals(ndn, L), g[h], 2 * w[h])]
        c, d = [v.ctypes.data_as(ctypes.c_void_p) for v in arrays], ctypes.c_double
        lib.setup(dims.ctypes.data_as(ctypes.c_void_p), d(L), d(rs), c[0], len(arrays[0]), c[1], c[2], c[3], int(h.sum()), c[4], c[5], d(a), d(zero), d(madelung))

    def __call__(self, x, zeros=False):
        """with zeros=True also the gradient of log|D| and the part of the energy that diverges at the zeros, for psi = e^U D"""
        x = np.ascontiguousarray(x, float)
        r = [np.empty(len(x)), np.empty(len(x)), np.empty_like(x), np.empty(len(x))] + ([np.empty_like(x), np.empty(len(x))] if zeros else [])
        lib.evaluate(len(x), *(v.ctypes.data_as(ctypes.c_void_p) for v in (x, *r)), *([None, None] * (not zeros)))
        return r


class Trap:
    """10 particles in a harmonic trap with a guide of the wrong width, exp(-a r^2 / 2). The exact energy is 1 per particle, the guide gives (a + 1/a) / 2."""
    n, L = 10, None

    def __init__(self, a):
        self.a = float(a)

    def __call__(self, x):
        r2 = (x * x).sum(1)
        return -self.a * r2 / 2, np.ones(len(x)), -self.a * x, x.shape[1] * self.a / 2 + (1 - self.a ** 2) * r2 / 2
