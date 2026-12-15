# SPDX-License-Identifier: Apache-2.0
"""Density-mode corrections for square_26_P_13_13_50. Coordinates in box units."""
from itertools import product
import numpy as np

N = 26
L = 50 * np.sqrt(np.pi*N)
DEN = 2*L**2*N
A, B, Q = np.array([(3, -4), (2, 6), (2, 1)])
C = A+B
POWER = (A, np.array([5, 0]), C, B)
TERMS = [(k, -k) for k in POWER]
TERMS += [(A+i*Q, B-i*Q, -C) for i in (0, 1, -1)]
TERMS += [(k+i*Q, k-i*Q, -k, -k) for i in (1, 2) for k in (A, B, C)]
assert all(not np.any(sum(t)) for t in TERMS)
P = len(TERMS)


def orbits():
    # Overall inversion conjugates the product, leaving its real part unchanged.
    waves, orbs = {}, []
    for term in TERMS:
        indices = []
        for swap, sign in product((False, True), (-1, 1)):
            ks = np.asarray(term)[:, ::-1 if swap else 1] * [1, sign]
            indices.append([waves.setdefault(tuple(k), len(waves)) for k in ks])
        orbs.append(np.array(indices))
    return np.array(list(waves)), orbs


WAVES, ORBITS = orbits()


def derivatives(x):
    """Return real features, gradients and Laplacians using the product rule."""
    x = x.reshape(-1, N, 2)
    k = WAVES*(2*np.pi)
    phase = np.exp(1j*(k @ x.transpose(0, 2, 1)))/np.sqrt(N)
    rho = phase.sum(-1)
    dr = (phase[..., None]*(1j*k[:, None, :])).reshape(len(x), len(k), -1)
    lr = -rho*(k*k).sum(-1)
    f = np.zeros((len(x), P))
    grad = np.zeros((len(x), P, 2*N))
    lap = np.zeros_like(f)
    for i, orbit in enumerate(ORBITS):
        for a, *tail in orbit:
            v, g, l = rho[:, a], dr[:, a], lr[:, a]
            for b in tail:
                u, d = rho[:, b], dr[:, b]
                l = l*u+v*lr[:, b]+2*np.einsum('ij,ij->i', g, d)
                g = g*u[:, None]+d*v[:, None]
                v = v*u
            f[:, i] += v.real
            grad[:, i] += g.real
            lap[:, i] += l.real
    return f/4, grad/4, lap/4


def operators(x, g):
    f, df, lf = derivatives(x)
    a = -(lf+2*np.einsum('bij,bj->bi', df, g))/DEN
    return f, a, (df @ df.transpose(0, 2, 1))/DEN


def check():
    rng = np.random.default_rng(147)
    x = rng.random((3, N, 2))
    f, g, l = derivatives(x)
    def value(x):
        rho = np.exp((2j*np.pi)*(x@WAVES.T)).sum(axis=1)/np.sqrt(N)
        return np.stack([rho[:, o].prod(axis=2).real.mean(axis=1) for o in ORBITS], axis=1)
    for y in (x, (x+[.18, -.38])%1, x[:, ::-1], x[:, :, ::-1], x*[1, -1]):
        np.testing.assert_allclose(value(y), f, atol=1e-12)
    h = 2e-4
    d = np.eye(2*N).reshape(-1, N, 2)*h
    plus, minus, pp, mm = [np.stack([value(x+s*row) for row in d], axis=-1) for s in [1, -1, 2, -2]]
    fd = (8*(plus-minus)-(pp-mm))/(12*h)
    ld = (16*(plus+minus)-(pp+mm)-30*f[..., None]).sum(-1)/(12*h**2)
    np.testing.assert_allclose(g, fd, rtol=2e-6, atol=6e-6)
    np.testing.assert_allclose(l, ld, rtol=2e-6, atol=2e-4)
    np.testing.assert_allclose(g.reshape(len(x), P, N, 2).sum(2), 0, atol=1e-12)
    print("Maximum gradient and Laplacian errors", abs(g-fd).max(), abs(l-ld).max())


if __name__ == "__main__":
    check()
