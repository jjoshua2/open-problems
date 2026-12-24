"""HEG2D square cell, 114 electrons (57 up, 57 down), rs = 30: Slater-Jastrow-backflow state with Gaussian crowding and a single R backflow term.

build(instance) returns apply(params, x) -> (sign, log|psi|). x has shape (batch, 228): positions in bohr, the 57
spin-up electrons first. All weights come from checkpoint.npz:

    base, patch, residual   pair Jastrow, backflow, charge shells and two gated short-range corrections
    inner, inner_gaussian   first arcsinh correction
    outer, fields, charge   second arcsinh correction: short-range part, products of three radial vector fields,
                            and weights of the charge structure factor by shell
    crowd                   Gaussian coordination terms inside the second arcsinh
    rnode                   coefficient of the R displacement of the Slater coordinates

arcsinh is written out as log(z + sqrt(z^2 + 1)), because the verifier does not accept the asinh operation.
"""
from itertools import product

import jax
import jax.numpy as jnp
import numpy as np

N, M, RS = 114, 57, 30.0
L = np.sqrt(np.pi * N)
K = 2.0 * np.pi / L
OFF = 1.0 - np.eye(N)
TRIL = np.tril_indices(4)

# Squared lengths of the integer wave vectors that share one weight in `charge`.
BANDS = [[1], [2], [4], [5], [8], [9], [10], [13], [16], [17], [18], [20], [25], [26], [29], [32],
         [34, 36, 37, 40, 41], [45, 49, 50, 52], [53, 58, 61], [64, 65, 68, 72, 73, 74], [80, 81, 82, 85],
         [89, 90, 97, 98, 100, 101], [104, 106, 109, 113, 116, 117], [121, 122, 125, 128, 130],
         [136, 137, 144, 145, 146, 148, 149], [153, 157, 160, 162, 164, 169], [170, 173, 178, 180, 181], [185],
         [193, 194, 196, 197, 200, 202, 205, 208], [212, 218, 221, 225, 226, 229],
         [232, 233, 234, 241, 242, 244, 245, 250], [256, 257, 260, 261, 265, 269, 272, 274], [277, 281]]
_BAND = {q: j for j, band in enumerate(BANDS) for q in band}
_WAVES = np.array([v for v in product(range(-16, 17), repeat=2) if v > (0, 0) and v[0] ** 2 + v[1] ** 2 in _BAND])
_WAVE_BAND = np.array([_BAND[a * a + b * b] for a, b in _WAVES])

_MODES = np.array(sorted((v for v in product(range(-8, 9), repeat=2) if v > (0, 0)),
                         key=lambda v: v[0] ** 2 + v[1] ** 2))
_SQ = (_MODES ** 2).sum(1)
_SHELLS = [np.flatnonzero(_SQ == s) for s in np.unique(_SQ)[:8]]


def asinh(z):
    return jnp.log(z + jnp.sqrt(z * z + 1.0))


def gate(value, scale, order):
    z = value / scale
    u = z / jnp.sqrt(1.0 + z * z)
    return scale * (asinh(z) + (order >= 1) * u ** 3 / 6.0 + (order >= 2) * 0.175 * u ** 5)


def short_range(x, p):
    """Compact pair and many-body polynomial. Returns the raw value; p has 20 or 30 coefficients and an offset."""
    v = x[:, None, :] - x[None, :, :]
    v = (v - L * jnp.round(v / L)) / 3.0
    t = (v * v).sum(-1)
    y = t - 0.42
    w = jnp.maximum(1.0 - t, 0.0) ** 3 * OFF
    s = np.where(np.arange(N) < M, 1.0, -1.0)
    sig = s[:, None] * s[None, :]
    poly = p[4] + p[9] * sig
    for j in range(3, -1, -1):
        poly = poly * y + p[j] + p[j + 5] * sig
    raw = 0.5 * (poly * w).sum()
    W = jnp.stack([w, y * w, w * sig, y * w * sig])
    f = jnp.einsum("aij,ijd->aid", W, v)
    gram = jnp.einsum("aid,bid->ab", f, f) - jnp.einsum("aij,bij,ij->ab", W, W, t)
    raw = raw + (gram[TRIL] * p[10:20]).sum()
    if p.shape[0] == 23:                      # offset, gate scale and gate order follow the 20 coefficients
        return raw + p[20]
    T = jnp.einsum("aij,ijk,ijl->aikl", W, v, v)
    T = T - jnp.einsum("aij,ij->ai", W, t)[:, :, None, None] * np.eye(2) / 2
    quad = jnp.einsum("aikl,bikl->ab", T, T) - 0.5 * jnp.einsum("aij,bij,ij->ab", W, W, t * t)
    return raw + p[30] + (quad[TRIL] * p[20:30]).sum()


def periodic(x):
    """Smooth periodic displacement s and half squared distance t of every pair."""
    angle = K * (x[:, None] - x[None, :])
    v = 1.0 - jnp.cos(angle)
    t = (v + v ** 2 / 6.0 + 2.0 * v ** 3 / 45.0).sum(-1) / (K * K)
    s = jnp.sin(angle) * (1.0 + v / 3.0 + 2.0 * v ** 2 / 15.0) / K
    return s, t


def single(p, X):
    x = X.reshape(N, 2) / RS
    b = p["base"]

    # Pair Jastrow with the exact cusps, backflow, and eight charge shells.
    v = x[:, None] - x[None, :]
    v = v - L * jnp.round(v / L)
    dist = RS * jnp.sqrt(jnp.where(OFF > 0, (v * v).sum(2), 1.0))
    rc = b[40]
    cut = jnp.minimum(0.0, dist - rc) ** 3 * OFF
    same = (np.arange(N) < M)[:, None] == (np.arange(N) < M)[None, :]

    def pair(i, cusp):
        c = b[i:i + 8]
        w = c[7]
        for j in range(6, 0, -1):
            w = w * dist + c[j]
        if cusp:
            w = w * dist + (3.0 * c[0] * rc ** 2 - cusp) / rc ** 3
        return (w * dist + c[0]) * cut

    J = 0.5 * jnp.where(same, pair(0, 1.0 / 3.0), pair(8, 1.0)).sum()
    y = x + (v * jnp.where(same, pair(16, 0.0), pair(24, 0.0))[:, :, None]).sum(1)
    # Single R backflow term: displacement into Slater coordinates only.
    s_per, t_per = periodic(x)
    y = y + p["rnode"][0] * (jnp.exp(-2.0 * t_per) * 2.0 * t_per)[..., None].__mul__(s_per).sum(1)
    for j, shell in enumerate(_SHELLS):
        phase = x @ (K * _MODES[shell]).T
        J = J + b[32 + j] * (jnp.cos(phase).sum(0) ** 2 + jnp.sin(phase).sum(0) ** 2 - N).sum()

    # One determinant per spin at the backflow coordinates.
    sign = 1.0
    for Y in (y[:M], y[M:]):
        q = Y @ (K * _MODES[:M // 2]).T
        s, logdet = jnp.linalg.slogdet(jnp.concatenate([jnp.ones((M, 1)), jnp.cos(q), jnp.sin(q)], axis=1))
        J, sign = J + logdet, sign * s

    J = J + gate(short_range(x, p["patch"]), p["patch"][21], 2)
    J = J + gate(short_range(x, p["residual"]), 2.0, 2)

    s, t = periodic(x)
    gauss = jnp.exp(-2.0 * t)[..., None] * s
    inner = short_range(x, p["inner"]) + p["inner_gaussian"] * ((gauss.sum(1) ** 2).sum() - (gauss * gauss).sum())
    J = J + asinh(inner)

    # Outer correction: three vector fields, charge structure factor and Gaussian coordination numbers.
    r = jnp.sqrt(2.0 * t + 0.09)
    g = jnp.exp(-2.0 * t)
    h = jnp.stack([g, 2.0 * g * t, (3.5 / (1.0 + 2.5 * r)) ** 2 / r])[..., None] * s
    u = h.sum(2)
    Z = jnp.einsum("aid,bid->ab", u, u) - jnp.einsum("aijd,bijd->ab", h, h)
    q = x @ (K * _WAVES).T
    charge = (jnp.cos(q).sum(0) ** 2 + jnp.sin(q).sum(0) ** 2) / N - 1.0
    c = jnp.exp(-2.0 * t / 2.25) * OFF
    a1, a2, a3 = p["crowd"]
    crowd = 0.5 * a1 * c.sum() + (0.5 * a2 - a3) * (c * c).sum() + a3 * (c.sum(1) ** 2).sum()
    outer = short_range(x, p["outer"]) + (p["fields"] * Z).sum() + p["charge"][_WAVE_BAND] @ charge + crowd
    return sign, J + asinh(outer)


def build(instance):
    p = instance["params"]
    if (instance["model"], instance["lattice"], int(p["N_up"]), int(p["N_dn"]), float(p["rs"])) != (
            "HEG2D", "square", M, M, RS):
        raise ValueError("this state is for HEG2D/square_114_P_57_57_30 only")

    def apply(params, x):
        return jax.vmap(lambda X: single(params, X))(x)
    return apply
