# SPDX-License-Identifier: Apache-2.0
"""Pinned Gamma crystal. Standalone float64 JAX state for triangular_91_P_91_0_40.

build(instance)(params, x) accepts a batch of flattened Cartesian bohr coordinates.
pinned(params, x) accepts one (91,2) array in Wigner-Seitz radii.
Both return sign and log magnitude. No sampling or native code here.
"""
import jax
import jax.numpy as jnp
import numpy as np

N = 91
RS = 40.
SIDE = np.sqrt(2 * np.pi * N / np.sqrt(3.))
L = SIDE * np.array([[1., 0.], [.5, np.sqrt(.75)]])
U = np.array([[9, 1], [-1, 10]])
UNIT = np.linalg.solve(U, L)
_A = np.array([(i, j) for i in range(-16, 17) for j in range(-16, 17)])
_F = _A @ np.linalg.inv(U)
SITE = _A[((_F >= -1.e-9) & (_F < 1. - 1.e-9)).all(1)] @ UNIT
RADII = np.array([.85, 1.20, 1.60, 2.15, 2.65, 3.04, 4.1, 5.5, 7.58])


def _image(d):
    # Fractional rounding alone cuts the support of the site orbitals in a
    # 60-degree cell. Move to the nearest of the central and adjacent images.
    b = d[..., 1] / np.sqrt(.75)
    a = d[..., 0] - .5 * b
    a -= SIDE * jnp.rint(a / SIDE)
    b -= SIDE * jnp.rint(b / SIDE)
    move_a = (jnp.abs(2 * a + b) > SIDE) & (jnp.abs(a) >= jnp.abs(b))
    move_b = (~move_a) & (jnp.abs(a + 2 * b) > SIDE)
    a -= jnp.where(move_a, SIDE * jnp.sign(a), 0.)
    b -= jnp.where(move_b, SIDE * jnp.sign(b), 0.)
    return jnp.stack((a + .5 * b, np.sqrt(.75) * b), axis=-1)


def _asinh(x):
    # Real, cancellation-free log1p formula using elementary HLO operations.
    a = jnp.where(x >= 0., x, -x)
    b = jnp.log1p(a + a * a / (1. + jnp.sqrt(1. + a * a)))
    return jnp.where(x >= 0., b, -b)


def _gate(v, scale, order):
    t = v / scale
    u = t / jnp.sqrt(1. + t * t)
    return scale * (_asinh(t) + jnp.where(order >= 1, u**3 / 6., 0.)
                    + jnp.where(order >= 2, .175 * u**5, 0.))


def _distinct(field, weight, norm2):
    # Ordered distinct neighbours of each electron. Remove self-contractions
    # for both ends of every undirected bond.
    s = jnp.einsum("ijd,ijk->idk", field, weight).reshape(-1, weight.shape[-1])
    w = weight.reshape(-1, weight.shape[-1])
    return s.T @ s - w.T @ (w * norm2.reshape(-1, 1))


def _gates(params, d, d2, off):
    p = params["p"]
    u = d / 3.
    t = d2 / 9.
    y = t - .42
    h = jnp.maximum(1. - t, 0.)**3 * off
    hy = h * y
    pair = .5 * jnp.stack((h, hy, hy*y, hy*y**2, hy*y**3)).sum((1, 2))
    # Both channels are identical for the polarized state. The four
    # original radial fields [h, hy, h, hy] reduce exactly to two.
    w = jnp.stack((h, hy), -1)
    dip = _distinct(u, w, t)
    x, z = u[..., 0], u[..., 1]
    q = jnp.stack((x*x-z*z, 2*x*z), -1) / np.sqrt(2.)
    quad = _distinct(q, w, .5 * t**2)
    rows, cols = np.tril_indices(4)
    selectors = (rows % 2, cols % 2)
    v = p[39] + pair @ (p[19:24] + p[24:29]) + dip[selectors] @ p[29:39]
    b = (p[72] + pair @ (p[42:47] + p[47:52]) + dip[selectors] @ p[52:62]
         + quad[selectors] @ p[62:72])
    second = _gate(b, params.get("inner", 2.), 2)
    if "ceiling" in params:
        top, beta = params["ceiling"]
        second -= jnp.logaddexp(0., beta * (second - top)) / beta
    return _gate(v, p[40], p[41]) + second


def _flow(p, x, d, d2, r):
    g = jnp.exp(-d2)
    R = jnp.sqrt(d2 + .09)
    raw = jnp.stack((g, d2*g, (3.5 / (1. + 2.5*R))**2 / R), -1)
    w = raw * jnp.maximum(1. - (d2[..., None]/36.)**4, 0.)**3
    gram = _distinct(d, w, d2)
    terms = gram[np.array([0,1,2,0,0,1]), np.array([0,1,2,1,2,2])]
    mix = _asinh(p[98] + terms @ p[89:95])
    poly = p[80]
    for k in range(79, 72, -1):
        poly = poly * r + p[k]
    eta = poly * jnp.minimum(r - p[100], 0.)**3 + w @ p[95:98]
    return x + (d * eta[..., None]).sum(1), mix


def _density(params, x):
    # Real part of rho_a rho_b [rho_c], where rho_0=1 denotes no third
    # factor. Frequencies occur in opposite pairs, so evaluate half.
    phase = x @ params["waves"].T
    c, s = jnp.cos(phase).sum(0), jnp.sin(phase).sum(0)
    c = jnp.concatenate((jnp.ones(1), c, c))
    s = jnp.concatenate((jnp.zeros(1), s, -s))
    a, b, k = params["indices"].T
    ab = c[a]*c[b] - s[a]*s[b]
    imag = c[a]*s[b] + s[a]*c[b]
    return (ab*c[k] - imag*s[k]) @ params["coeff"]


def pinned(params, x):
    p = params["p"]
    d = _image(x[:, None, :] - x[None, :, :])
    d2 = (d*d).sum(-1)
    eye = jnp.eye(N, dtype=x.dtype)
    off = 1. - eye
    r = jnp.sqrt(d2 + eye)
    z = r[..., None] / jnp.asarray(RADII)
    pair = .5 * ((off[..., None] * jnp.maximum(1. - z, 0.)**4
                 * (1. + 4.*z)).sum((0, 1)) @ (p[1:10] + p[10:19]))
    cusp = -(RS / 3.) * (1.3 / 12.) * (off * jnp.maximum(1. - r/1.3, 0.)**6).sum()
    amp = pair + cusp + _gates(params, d, d2, off)
    if "waves" in params:
        amp += _density(params, x)
    y, mix = _flow(p, x, d, d2, r)
    ds = _image(y[:, None, :] - jnp.asarray(SITE)[None, :, :])
    t = (ds*ds).sum(-1)
    u = jnp.clip((1. - 4.*t/SIDE**2)/.36, 0., 1.)
    taper = u**3 * (10. + u * (6.*u - 15.))
    sign, logdet = jnp.linalg.slogdet(jnp.exp(-.5 * p[0] * t) * taper)
    return sign, logdet + amp + mix


def build(instance):
    p = instance["params"]
    tw = p.get("twist", "Gamma")
    if (instance["model"] != "HEG2D" or instance["lattice"] != "triangular"
            or (int(p["N_up"]), int(p["N_dn"]), float(p["rs"])) != (N, 0, RS)
            or tw not in (None, "Gamma", [0, 0], (0, 0))):
        raise ValueError("Expected polarized HEG2D triangular 91, Gamma, rs=40")
    def single(params, x):
        return pinned(params, x.reshape(N, 2) / RS)
    return jax.vmap(single, in_axes=(None, 0))
