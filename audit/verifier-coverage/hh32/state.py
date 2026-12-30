"""Hubbard-Holstein chain as a product of tiles: psi(e, m) = prod_tiles sum_p c[e, p] prod_i <m_i| D(-(g/w) n_i) |p_i>.

c is a table over the electron configurations of a tile (N/2 up, N/2 down) and its residual phonon numbers p. D is the
displacement of an oscillator. <m|D(a)|p> is a Laguerre polynomial times a^(m-p), computed once for m <= 127."""
import itertools
import math

import jax
import jax.numpy as jnp
import numpy as np


def load_params(path):
    d = dict(np.load(path))
    return {k: jnp.asarray(d[k]) for k in ("c", "ph")}


def displaced(a, top, P):
    """exp(a^2/2) <m|D(a)|p>, by the recurrence sqrt(p+1) <m|D|p+1> = (sqrt(m) <m-1|D|p> - a <m|D|p>)."""
    lg = np.array([math.lgamma(m + 1) for m in range(top + 1)])
    M = np.zeros((top + 1, P + 1))
    M[:, 0] = [1.0 if a == 0 and m == 0 else 0.0 if a == 0 else math.copysign(1, a) ** m * math.exp(m * math.log(abs(a)) - 0.5 * lg[m])
               for m in range(top + 1)]
    root = np.sqrt(np.arange(top + 1))
    for p in range(P):
        M[:, p + 1] = (root * np.concatenate([[0], M[:-1, p]]) - a * M[:, p]) / math.sqrt(p + 1)
    return M


def build(inst):
    n, pr = inst["n_sites"], inst["params"]

    def log_psi(par, x):
        c, ph = par["c"], par["ph"].astype(jnp.int32)
        L, P = ph.shape[1], K
        x = x.astype(jnp.int32)
        dn, up, m = (x[:, k * n:(k + 1) * n].reshape(-1, L) for k in range(3))
        idn, iup = index[dn @ two], index[up @ two]
        f = table[dn + up, m]                                       # (tiles, L, P + 1)
        rows = jnp.arange(L)
        prod = jnp.prod(f[:, rows[None], ph], axis=-1)              # (tiles, residual configurations)
        amp = jnp.sum(c[jnp.maximum(idn, 0) * n1 + jnp.maximum(iup, 0)] * prod, axis=-1)
        amp = jnp.where((idn < 0) | (iup < 0), 0.0, amp).reshape(-1, n // L)
        lp = jnp.sum(jnp.log(jnp.abs(amp)), axis=1) + 1j * jnp.pi * jnp.sum(amp < 0, axis=1)
        # Every tile holds as many down as up electrons, an even number of each spin: joining the tiles gives no sign.
        return lp
    L, K = TILE
    conf = list(itertools.combinations(range(L), L // 2))
    n1 = len(conf)
    two = jnp.asarray(2 ** np.arange(L))
    ix = np.full(2 ** L, -1)
    for k, cc in enumerate(conf):
        ix[sum(2 ** i for i in cc)] = k
    index = jnp.asarray(ix)
    al = pr["g"] / pr["w"]
    table = jnp.asarray(np.stack([math.exp(-0.5 * (al * k) ** 2) * displaced(-al * k, 127, K) for k in range(3)]))
    return log_psi


TILE = (8, 4)
