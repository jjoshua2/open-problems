# SPDX-License-Identifier: Apache-2.0
"""Finite longitudinal displacement of the entire wave function, using y=T(x)."""
from itertools import product
import sys

import numpy as np
from scipy.special import erfc

from fit_modes import OUT
from modes import N, L, DEN

STEP = .01
Q = np.array([[2, 1], [2, -1], [1, 2], [-1, 2]])
K = 2*np.pi*Q
P = Q/np.sqrt(5)
I, J = np.triu_indices(N, 1)
assert abs(STEP)*2*np.pi*np.sqrt(5) < 1


def shift(x):
    phase = np.exp(1j*(x@K.T))
    return ((phase*phase.mean(1, keepdims=True).conj()).imag@P)/4


def jac(x, t):
    # Each mode contributes a signed weighted graph Laplacian times p p^T.
    phase = x@K.T
    pairs = np.cos(phase[:, :, None, :]-phase[:, None, :, :])
    block = (pairs @ (K[:, :, None]*P[:, None, :]).reshape(4, 4))*(t/(4*N))
    out = -block.reshape(len(x), N, N, 2, 2).transpose(0, 1, 3, 2, 4).reshape(len(x), 52, 52)
    diag = block.sum(2).reshape(len(x), N, 2, 2)
    i = np.arange(N)*2
    for a, b in product(range(2), repeat=2):
        out[:, i+a, i+b] += diag[:, :, a, b]
    return out+np.eye(52)


G = 2*np.pi*np.array([(i, j) for i, j in product(range(-7, 8), repeat=2)
                      if i > 0 or (i == 0 and j > 0)])
norm = np.linalg.norm(G, axis=1)
w = 2*np.pi*erfc(norm/7)/norm
G, w = G[w > 1e-15], w[w > 1e-15]


def potential(x):
    # Constants cancel in V(x)-V(y).
    d = x[:, I]-x[:, J]
    d -= np.rint(d)
    value = np.zeros(len(x))
    for a, b in product(range(-2, 3), repeat=2):
        r = np.sqrt((d[..., 0]+a)**2+(d[..., 1]+b)**2)
        value += (erfc(3.5*r)/r).sum(1)
    value += abs(np.exp(1j*(x@G.T)).sum(1))**2@w
    return value/(N*L)


def evaluate(y, g, t=STEP):
    x = y.copy()
    for _ in range(16):
        x = y-t*shift(x)
    assert abs(x+t*shift(x)-y).max() < 1e-12
    j = jac(x, t)
    sign, logdet = np.linalg.slogdet(j)
    assert np.all(sign == 1)
    h = np.linalg.solve(j, g[..., None]).reshape(y.shape)
    # d_g log det J(T^{-1}y). Central difference taken along J^{-1}g.
    eps = 1e-5/np.maximum(1., abs(h).max(axis=(1, 2), keepdims=True))
    plus, minus = [np.linalg.slogdet(jac(x+s*eps*h, t))[1] for s in (1, -1)]
    dlog = (plus-minus)/(2*eps.ravel())
    jg = (j.transpose(0, 2, 1)@g[..., None])[..., 0]
    correction = (((jg-g)*(jg+g)).sum(1)+dlog)/DEN+potential(x)-potential(y)
    return np.stack([-logdet, correction], axis=-1)


def check():
    import shear
    import square26_modes as classical
    rng = np.random.default_rng(5649)
    x = rng.random((3, N, 2))
    v = rng.normal(size=x.shape)
    np.testing.assert_allclose(shift(x), shear.fields(x)[:, 0], atol=1e-13)
    h = 1e-6
    diff = v+STEP*(shift(x+h*v)-shift(x-h*v))/(2*h)
    np.testing.assert_allclose(diff, (jac(x, STEP)@v.reshape(3, 52, 1)).reshape(v.shape),
                               atol=1e-9, rtol=0)
    val = np.array([classical.calc(y)[0]/(N*L) for y in x])
    np.testing.assert_allclose(np.diff(val), np.diff(potential(x)), atol=1e-14)
    np.testing.assert_allclose(evaluate(x, v.reshape(3, 52), 0.), 0., atol=1e-13)


if __name__ == "__main__":
    check()
    if len(sys.argv) > 1:
        seed = int(sys.argv[1])
        with np.load(OUT/f"samples_{seed}.npz") as z:
            vals = [evaluate(x.reshape(-1, N, 2), g)
                    for x, g in zip(z["positions"], z["gradient"])]
            np.savez_compressed(OUT/f"move_{seed}.npz", base=z["energy"], change=vals)
