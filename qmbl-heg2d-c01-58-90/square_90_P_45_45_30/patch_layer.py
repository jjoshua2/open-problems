# Apache-2.0. No-fit three-electron patch of research/heg-periodic-fields/exchange/patch.py
# (log_patch and frozen), written in JAX. Coordinates in units of rs.
import numpy as np
import jax.numpy as jnp

def asinh_(z):
    return jnp.log(z + jnp.sqrt(z * z + 1.0))

def gate(val, scale, order):
    z = val / scale
    u = z / jnp.sqrt(1.0 + z * z)
    return scale * (asinh_(z) + (order >= 1) * u ** 3 / 6.0 + (order >= 2) * 0.175 * u ** 5)

def log_patch23(x, p):
    """exchange patch (23 params) with its gate."""
    n, d = x.shape
    L = np.sqrt(n * np.pi)
    v = x[:, None, :] - x[None, :, :]
    v = v - L * jnp.round(v / L)
    v = v / 3.0
    t = (v * v).sum(-1); y = t - 0.42
    w = jnp.maximum(1.0 - t, 0.0) ** 3 * (1.0 - jnp.eye(n))
    s = jnp.where(jnp.arange(n) < n // 2, 1.0, -1.0)
    sig = s[:, None] * s[None, :]
    poly = p[4] + p[9] * sig
    for j in range(3, -1, -1):
        poly = poly * y + p[j] + p[j + 5] * sig
    raw = 0.5 * (poly * w).sum()
    W = jnp.stack([w, y * w, w * sig, y * w * sig])
    fields = jnp.einsum('aij,ijd->aid', W, v)
    gram = jnp.einsum('aid,bid->ab', fields, fields) - jnp.einsum('aij,bij,ij->ab', W, W, t)
    raw = raw + (gram[np.tril_indices(4)] * p[10:20]).sum()
    return gate(raw + p[20], p[21], p[22])
