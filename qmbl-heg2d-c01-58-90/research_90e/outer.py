"""Outer layers for C-01, reimplemented in JAX from the packaged 74/114 crowding state
(research/heg2d-crowd30/submission-crowd30/state.py, fork branch heg2d-crowd30-submission @ 00423fe7)
and exchange/patch.py frozen start. Coordinates: the layer sees x in units of rs = 30.
"""
import json
from itertools import product
import numpy as np
import jax.numpy as jnp

SRC = '/workspace/c01_58_90/src/research'

def asinh_(z):
    return jnp.log(z + jnp.sqrt(z * z + 1.0))

def log_patch31(x, p):
    """Raw (ungated) 31-parameter block: 10 pair + 10 dipole Gram + 10 quadrupole Gram + offset. x in rs units."""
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
    tensor = jnp.einsum('aij,ijk,ijl->aikl', W, v, v)
    tensor = tensor - jnp.einsum('aij,ij->ai', W, t)[:, :, None, None] * jnp.eye(d) / d
    quad = jnp.einsum('aikl,bikl->ab', tensor, tensor) - (1.0 - 1.0 / d) * jnp.einsum('aij,bij,ij->ab', W, W, t * t)
    return raw + p[30] + (quad[np.tril_indices(4)] * p[20:30]).sum()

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

def frozen(n, rs=30.0, d=2):
    ref = json.load(open(SRC + '/heg-periodic-fields/exchange/portable.json'))['reference'][str(d)]
    p = np.array(ref, dtype=float)
    count, r = (64, 30) if d == 2 else (54, 90)
    p[:21] *= rs / r
    p[20] *= n / count
    p[21:] = [1.5 * n / count, 2.]
    return p

def gaussian_feature(x):
    n, d = x.shape
    L = np.sqrt(n * np.pi)
    k = 2.0 * np.pi / L
    angle = k * (x[:, None] - x[None, :])
    v = 1.0 - jnp.cos(angle)
    t = (v + v ** 2 / 6.0 + 2.0 * v ** 3 / 45.0).sum(-1) / (k * k)
    f = jnp.sin(angle) * (1.0 + v / 3.0 + 2.0 * v * v / 15.0) / k
    h = jnp.exp(-2.0 * t)[:, :, None] * f
    return (h.sum(1) ** 2).sum() - (h * h).sum()

# ---- crowding-state records of 74 / 114 ----
_CROWD = json.load(open(SRC + '/heg2d-crowd30/submission-crowd30/checkpoint.json'))
_CK = None
def _ckpt():
    global _CK
    if _CK is None:
        import re
        s = open(SRC + '/heg2d-crowd30/submission-crowd30/state.py').read()
        m = re.search(r"_CKPT = json\.loads\('(.*?)'\)", s, re.S)
        _CK = json.loads(m.group(1).encode().decode('unicode_escape'))
    return _CK

def crowd_record(src_n):
    return _CROWD[str(src_n)]

def bands_for(n, rec_bands):
    """Keep the band structure of the source record but rebuild rows for size n (k in units 2pi/L)."""
    return rec_bands

def outer_features(n, rec):
    """Return dict of feature functions of x (rs units) for the outermost asinh layer."""
    k_scaled = 2.0 * np.pi / np.sqrt(n * np.pi)
    lk = {zz: j for j, band in enumerate(rec['bands']) for zz in band}
    rows = [tt for tt in product(range(-20, 21), repeat=2)
            if tt > (0, 0) and tt[0] * tt[0] + tt[1] * tt[1] in lk]
    Glow = jnp.asarray(k_scaled * np.array(rows, dtype=float))
    band_of = np.array([lk[tt[0] ** 2 + tt[1] ** 2] for tt in rows])
    nb = len(rec['bands'])
    B = jnp.asarray(np.eye(nb)[band_of])  # (nrows, nbands)
    def feats(x):
        dx = x[:, None] - x[None, :]
        ang = k_scaled * dx; vv = 1.0 - jnp.cos(ang)
        tt = 2.0 * (vv + vv ** 2 / 6.0 + 2.0 * vv ** 3 / 45.0).sum(-1) / (k_scaled * k_scaled)
        s = jnp.sin(ang) * (1.0 + vv / 3.0 + 2.0 * vv ** 2 / 15.0) / k_scaled
        rr = jnp.sqrt(tt + 0.09); gg = jnp.exp(-tt)
        h = jnp.stack([gg, gg * tt, (3.5 / (1.0 + 2.5 * rr)) ** 2 / rr], 0)[..., None] * s
        u = h.sum(2)
        Z = jnp.einsum('aid,bid->ab', u, u) - jnp.einsum('aijd,bijd->ab', h, h)
        q = x @ Glow.T
        ch = (jnp.cos(q).sum(0) ** 2 + jnp.sin(q).sum(0) ** 2) / n - 1.0
        chb = ch @ B
        gv = jnp.exp(-2.0 * (vv + vv * vv / 6.0 + 2.0 * vv ** 3 / 45.0).sum(-1) / (k_scaled * k_scaled * 2.25)) * (1.0 - jnp.eye(n))
        S1 = 0.5 * gv.sum()
        S2 = 0.5 * (gv * gv).sum()
        C = (gv.sum(1) ** 2).sum() - (gv * gv).sum()
        return dict(Z=Z, charge=chb, crowd=jnp.stack([S1, S2, C]))
    return feats
