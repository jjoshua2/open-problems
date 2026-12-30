"""One set of numbers for the smooth Slater-Jastrow-backflow state at every size and density (balanced closed shells in a square cell).

A cell's parameters are linear in the shared ones: theta(N, rs) = A(N, rs) Theta + b(rs), so a joint fit is a Newton step in Theta with the curvature of every
cell pulled back through A.  What is known is built in, what is not known gets a basis:

- pair functions, three-electron field: lengths in rs, charge terms times sqrt(rs) (zero-point motion against the Coulomb force);
- the contact of two electrons goes like rs instead.  The state's cusp term rs c r exp(-r^2) reaches to 2 rs, so what it does beyond contact is taken out
  with the smooth pair functions (b).  Without this split a state carried from rs 30 to 10 loses 12% of its energy, with it 1% (26 electrons);
- waves: a function of |q| rs divided by N, the charge part with the q^(-3/2) of the plasmons of a 2D gas;
- ripples: one per neighbour distance, in rs, times sqrt(rs);
- pairing beyond the Fermi sea: a function of |q|^2 / kF^2 at the cell's own open shells;
- every number then depends on density through 1, s, s^2 with s = log(rs / 20), and on size through 1 and NU(N) = 26 / N - 1/2.

The constant f0 of the three-electron field belongs to a cell: free in training, set by the median of the field's argument in a new cell."""

import numpy as np

SHAPE = dict(u=(7, 2), h=(7, 2), p=(8,), ps=(8,), fg=(4, 2), fv=(4, 3), ft=(4, 3), fs=(8,), f0=(), orb=(3,), flow=(2,), ur=(12, 2))
ORDER = sorted(SHAPE)  # the order of jax.flatten_util.ravel_pytree
SIZE = {k: int(np.prod(SHAPE[k])) for k in ORDER}
START = dict(zip(ORDER, np.cumsum([0] + [SIZE[k] for k in ORDER])))
n = sum(SIZE.values())
WAVE = {
    "p": (lambda q: q**-1.5 * np.exp(-(q**2)), lambda q: np.exp(-(q**2)), lambda q: np.exp(-(q**2) / 2.25), lambda q: q**2 * np.exp(-(q**2) / 2.25)),
    "ps": (lambda q: np.exp(-(q**2)) / q, lambda q: np.exp(-(q**2)), lambda q: np.exp(-(q**2) / 2.25), lambda q: q**2 * np.exp(-(q**2) / 2.25)),
    "fs": (lambda q: np.exp(-(q**2)), lambda q: np.exp(-(q**2) / 2.25), lambda q: np.exp(-(q**2) / 6)),
    "orb": (lambda z: np.exp(-(z - 1) / 0.3), lambda z: np.exp(-(z - 1))),
}


WIDTHS = np.array([0.34, 0.48, 0.68, 0.95, 1.35, 1.9, 2.7])


def _tail():
    """r exp(-r^2) beyond contact in the state's Gaussians"""
    r = np.linspace(0, 5, 400)
    G = np.exp(-(r[:, None] ** 2) / 2 / WIDTHS**2)
    w = np.clip(1 - np.exp(-((r / 0.9) ** 6)), 1e-3, 1) * np.sqrt(r + 0.05)
    return np.linalg.lstsq(np.r_[G * w[:, None], 0.018 * np.eye(7)], np.r_[r * np.exp(-r * r) * w, np.zeros(7)], rcond=None)[0]


TAIL = _tail()


def offset(rs):
    b = np.zeros(n)
    b[START["u"] : START["u"] + 14] = -rs * np.outer(TAIL, [1 / 3, 1]).ravel()
    return b


def known(N, rs, basis="full"):
    return offset(rs)


def flat(P):
    """states of one cell may have four wave shells and no ripples"""
    P = {**P, **{k: np.append(P[k], np.zeros(8 - len(P[k]))) for k in ("p", "ps")}}
    return np.concatenate([np.ravel(P.get(k, np.zeros(SHAPE[k]))) for k in ORDER]).astype(float)


def widen(Q, basis="full"):
    """shared numbers fitted without ripples (the last block)"""
    return np.r_[Q, np.zeros(matrix(26, 30, basis).shape[1] - len(Q))]


def unflat(t):
    return {k: t[START[k] : START[k] + SIZE[k]].reshape(SHAPE[k]) for k in ORDER}


def scale(N, rs):
    """physical scaling of every cell parameter, relative to 26 electrons at rs 30"""
    r, v = np.sqrt(rs / 30), 26 / N
    return np.concatenate([np.full(SIZE[k], dict(u=r, h=1, p=r * v, ps=v, fg=r, fv=r, ft=r, fs=r * v, f0=1, orb=1, flow=v, ur=r)[k]) for k in ORDER])


def momenta(N):
    """|q| rs of the first eight shells and |q|^2 / kF^2 of the three lowest open ones"""
    m = np.unique([a * a + b * b for a in range(13) for b in range(13)])[1:]
    count = lambda c: sum(a * a + b * b <= c for a in range(-12, 13) for b in range(-12, 13))
    top = next(c for c in m if count(c) == N // 2)
    return 2 * np.sqrt(np.pi / N) * np.sqrt(m[:8]), m[m > top][:3] / (N / 2 / np.pi)


def law(N, rs, basis="full"):
    s, v = np.log(rs / 20), 26 / N - 0.5
    return np.array(dict(full=[1, s, s * s, v], one=[1.0])[basis])


def matrix(N, rs, basis="full"):
    """A without f0, whose rows are zero: cell parameters by (shape numbers x basis)"""
    q, z = momenta(N)
    blocks = []
    for k in ORDER:
        if k == "f0":
            continue
        shape = np.stack([f(z if k == "orb" else q) for f in WAVE[k]], 1) if k in WAVE else np.eye(SIZE[k])
        B = np.zeros((n, shape.shape[1]))
        B[START[k] : START[k] + SIZE[k]] = shape
        blocks.append(np.kron(B, law(N, rs, basis)[None]))
    return scale(N, rs)[:, None] * np.concatenate(blocks, 1)


def lift(theta, N, rs, basis="full"):
    """shared numbers that give the state of one cell everywhere (constant term only)"""
    A = matrix(N, rs, "one")
    c = np.linalg.lstsq(A, theta - offset(rs), rcond=None)[0]
    first = np.zeros(len(law(N, rs, basis)))
    first[0] = 1
    return np.kron(c, first)


def cell(Q, N, rs, basis="full"):
    return matrix(N, rs, basis) @ Q + offset(rs)
