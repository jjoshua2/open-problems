"""law.py for the 3D gas (cubes, balanced closed shells) and the state of research/dress-3d (branch claude/project-thread-36o0v6).

Same construction.  What differs: contacts go like rs/4 and rs/2, plasmons give 1/q^2 instead of q^(-3/2), four wave shells are enough (at 54 electrons the
fourth is at |q| rs = 2.1, where they have died out), and the two-body parts of the three-electron field (fg, fs) are zero because they duplicate u and p."""

import numpy as np

from law import TAIL, WIDTHS

SHAPE = dict(u=(7, 2), h=(7, 2), p=(4,), ps=(4,), fg=(4, 2), fv=(4, 3), ft=(4, 3), fs=(8,), f0=(), orb=(3,), flow=(2,))
ORDER = list(SHAPE)  # the order of fn3.KEYS
SIZE = {k: int(np.prod(SHAPE[k])) for k in ORDER}
START = dict(zip(ORDER, np.cumsum([0] + [SIZE[k] for k in ORDER])))
n = sum(SIZE.values())
FIXED = ("fg", "fs")
RS0, N0 = 9, 14  # reference for the scaling
WAVE = {
    "p": (lambda q: q**-2.0 * np.exp(-(q**2) / 2), lambda q: np.exp(-(q**2) / 2), lambda q: q**2 * np.exp(-(q**2) / 2)),
    "ps": (lambda q: np.exp(-(q**2) / 2) / q, lambda q: np.exp(-(q**2) / 2), lambda q: q**2 * np.exp(-(q**2) / 2)),
    "orb": (lambda z: np.exp(-(z - 1) / 0.3), lambda z: np.exp(-(z - 1))),
}


def offset(rs):
    b = np.zeros(n)
    b[START["u"] : START["u"] + 14] = -rs * np.outer(TAIL, [1 / 4, 1 / 2]).ravel()
    return b


def rpa(N, rs):
    """the pair part of a cell from the random-phase approximation, with no free number (Gaskell 1961)

    -2 N p(q) = -1/S0 + sqrt(1/S0^2 + 12 rs / Q^4) with Q = |q| rs and S0 the structure factor of free electrons: plasmons at small Q, the contact term rs/2 at large
    Q.  It is not a power of rs in between.  The waves of the state take the part exp(-Q^2/2) of it, the Gaussians are fitted to the rest over the cell."""
    L = (4 * np.pi * N / 3) ** (1 / 3)
    k, kf = 2 * np.pi / L, (9 * np.pi / 4) ** (1 / 3)
    top = int(np.ceil(16 / k))
    a = np.arange(top + 1)
    Q2 = k * k * (a[:, None, None] ** 2 + a[None, :, None] ** 2 + a[None, None] ** 2)
    Q2[0, 0, 0] = 1
    x = np.minimum(np.sqrt(Q2) / 2 / kf, 1)
    S0 = 1.5 * x - 0.5 * x**3
    f = (-1 / S0 + np.sqrt(1 / S0**2 + 12 * rs / Q2**2)) / (-2 * N)
    wave = f * np.exp(-Q2 / 2)
    f = f - wave
    f[0, 0, 0] = 0
    m = 2.0 - (a == 0)  # both signs of every component
    f = f * m[:, None, None] * m[None, :, None] * m[None, None]
    d = np.random.default_rng(0).random((4000, 3)) * L / 2
    d[:2000] *= 1.5 / (L / 2)
    v = 1 - np.cos(k * d)
    r = np.sqrt(2 * (v * (1 + v / 6 + 2 * v * v / 45)).sum(1)) / k
    c = np.cos(k * d[:, :, None] * a)
    y = np.einsum("abc,ia,ib,ic->i", f, c[:, 0], c[:, 1], c[:, 2], optimize=True)
    G = np.c_[np.exp(-(r[:, None] ** 2) / 2 / WIDTHS**2), np.ones(len(r))]
    b = np.zeros(n)
    u = b[START["u"] : START["u"] + 14].reshape(7, 2)
    for spin, cusp, hole in ((0, 1 / 4, 0.7), (1, 1 / 2, 0.25)):
        w = np.clip(1 - np.exp(-((r / hole) ** 4)), 3e-2, 1)
        u[:, spin] = np.linalg.lstsq(np.r_[G * w[:, None], 3e-3 * np.sqrt(len(r)) * np.eye(8)], np.r_[(y - cusp * rs * r * np.exp(-r * r)) * w, np.zeros(8)], rcond=None)[0][:7]
    m2 = np.unique((np.round(Q2 / k / k)).astype(int).ravel())
    for i, s in enumerate(sorted(z for z in m2 if z > 0)[:4]):
        j = np.argwhere(np.round(Q2 / k / k) == s)
        j = next(t for t in j if t.any())
        b[START["p"] + i] = wave[tuple(j)]
    return b


def known(N, rs, basis="full"):
    return rpa(N, rs) if basis.startswith("rpa") else offset(rs)


def flat(P):
    return np.concatenate([np.ravel(P[k]) for k in ORDER]).astype(float)


def unflat(t):
    return {k: t[START[k] : START[k] + SIZE[k]].reshape(SHAPE[k]) for k in ORDER}


def scale(N, rs):
    r, v = np.sqrt(rs / RS0), N0 / N
    return np.concatenate([np.full(SIZE[k], dict(u=r, h=1, p=r * v, ps=v, fg=r, fv=r, ft=r, fs=r * v, f0=1, orb=1, flow=v)[k]) for k in ORDER])


def momenta(N):
    r = range(-6, 7)
    m2 = np.array([a * a + b * b + c * c for a in r for b in r for c in r])
    m = np.unique(m2)[1:]
    top = next(c for c in m if (m2 <= c).sum() == N // 2)
    k = 2 * np.pi / (4 * np.pi * N / 3) ** (1 / 3)
    return k * np.sqrt(m[:4]), m[m > top][:3] / (3 * N / 2 / 4 / np.pi) ** (2 / 3)


def law(N, rs, basis="full"):
    s, v = np.log(rs / 7), N0 / N - 0.4
    return np.array(dict(full=[1, s, s * s, v], wide=[1, s, s * s, s**3, v, v * s], rpa=[1, s, s * s, v], rpa6=[1, s, s * s, v, v * s, v * s * s], one=[1.0], rpa1=[1.0])[basis])


def matrix(N, rs, basis="full"):
    q, z = momenta(N)
    blocks = []
    for k in ORDER:
        if k == "f0" or k in FIXED:
            continue
        shape = np.stack([f(z if k == "orb" else q) for f in WAVE[k]], 1) if k in WAVE else np.eye(SIZE[k])
        B = np.zeros((n, shape.shape[1]))
        B[START[k] : START[k] + SIZE[k]] = shape
        blocks.append(np.kron(B, law(N, rs, basis)[None]))
    return scale(N, rs)[:, None] * np.concatenate(blocks, 1)


def lift(theta, N, rs, basis="full"):
    c = np.linalg.lstsq(matrix(N, rs, "one"), theta - known(N, rs, basis), rcond=None)[0]
    first = np.zeros(len(law(N, rs, basis)))
    first[0] = 1
    return np.kron(c, first)


def cell(Q, N, rs, basis="full"):
    return matrix(N, rs, basis) @ Q + known(N, rs, basis)
