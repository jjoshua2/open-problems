# SPDX-License-Identifier: Apache-2.0
"""Standalone pure-JAX float64 port of Codex's transferable 3-body correlation field
plus square SJB parent (research/heg-periodic-fields/exchange/patch.py, commit 50b0027).

Compatible with QMBL op_verify.py via `--state jax:state.py:build --params params.npz`.
Positions x are in Bohr, shape (2*N,) for single or (B, 2*N) for batched evaluation,
with spin-up block first (N_up = N_dn = N/2).
"""
from itertools import product
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp

_TRIL_I, _TRIL_J = np.tril_indices(4)


def make_single(instance):
    n = int(instance["n_sites"])
    p_inst = instance["params"]
    n_up = int(p_inst["N_up"])
    n_dn = int(p_inst["N_dn"])
    rs = float(p_inst["rs"])
    assert n == n_up + n_dn and n_up == n_dn, "Requires balanced spin-unpolarized 2D HEG"
    m = n // 2
    L = float(np.sqrt(np.pi * n))
    assert L >= 6.0, f"Cell too small for cutoff 3: L={L}"

    modes = sorted(
        [v for v in product(range(-8, 9), repeat=2) if v > (0, 0)],
        key=lambda v: v[0] ** 2 + v[1] ** 2,
    )
    a = np.array(modes, dtype=np.int64)
    sq = (a * a).sum(axis=1)
    assert m % 2 == 1 and sq[m // 2 - 1] < sq[m // 2], "Requires closed-shell square 2D HEG"

    k_all = a * (2.0 * np.pi / L)
    shells = np.unique(sq)[:8]
    shell_ks = [jnp.asarray(k_all[sq == l], dtype=jnp.float64) for l in shells]
    k_det = jnp.asarray(k_all[: m // 2], dtype=jnp.float64)

    same = jnp.asarray((np.arange(n) < m)[:, None] == (np.arange(n) < m)[None, :])
    mask = jnp.asarray(~np.eye(n, dtype=bool))
    off_diag = jnp.asarray(1.0 - np.eye(n, dtype=np.float64))
    s_spin = np.where(np.arange(n) < m, 1.0, -1.0)
    sig = jnp.asarray(s_spin[:, None] * s_spin[None, :], dtype=jnp.float64)
    ones_col = jnp.ones((m, 1), dtype=jnp.float64)

    def single(params, X):
        b = params["base"]
        p = params["patch"]

        x = X.reshape((n, 2)) / rs
        v = x[:, None, :] - x[None, :, :]
        v = v - L * jnp.round(v / L)

        # Base square SJB (patunz/Muse conventions)
        dist = rs * jnp.sqrt(jnp.where(mask, (v * v).sum(axis=2), 1.0))
        rc = b[40]
        cut = (jnp.minimum(0.0, dist - rc) ** 3) * mask

        def pair(i, gamma):
            c = b[i : i + 8]
            w = c[7]
            for j in range(6, 0, -1):
                w = w * dist + c[j]
            if gamma != 0.0:
                w = w * dist + (3.0 * c[0] * rc ** 2 - gamma) / (rc ** 3)
            return (w * dist + c[0]) * cut

        J = 0.5 * jnp.where(same, pair(0, 1.0 / 3.0), pair(8, 1.0)).sum()
        bf_w = jnp.where(same, pair(16, 0.0), pair(24, 0.0))
        y = x + (v * bf_w[:, :, None]).sum(axis=1)

        for j, ks in enumerate(shell_ks):
            phase = x @ ks.T
            J = J + b[32 + j] * (jnp.cos(phase).sum(axis=0) ** 2 + jnp.sin(phase).sum(axis=0) ** 2 - n).sum()

        sign = jnp.asarray(1.0, dtype=jnp.float64)
        for Y in (y[:m], y[m:]):
            q = Y @ k_det.T
            mat = jnp.concatenate([ones_col, jnp.cos(q), jnp.sin(q)], axis=1)
            s, vv = jnp.linalg.slogdet(mat)
            J = J + vv
            sign = sign * s

        # Transferable 3-body correlation field log_patch (on original coordinates x)
        u = v / 3.0
        t = (u * u).sum(axis=-1)
        yt = t - 0.42
        w_p = (jnp.maximum(1.0 - t, 0.0) ** 3) * off_diag

        poly = p[4] + p[9] * sig
        for j in range(3, -1, -1):
            poly = poly * yt + p[j] + p[j + 5] * sig
        raw = 0.5 * (poly * w_p).sum() + p[20]

        W = jnp.stack([w_p, yt * w_p, w_p * sig, yt * w_p * sig], axis=0)
        fields = jnp.einsum("aij,ijd->aid", W, u)
        gram = jnp.einsum("aid,bid->ab", fields, fields) - jnp.einsum("aij,bij,ij->ab", W, W, t)
        raw = raw + (gram[_TRIL_I, _TRIL_J] * p[10:20]).sum()

        z = raw / p[21]
        ug = z / jnp.sqrt(1.0 + z * z)
        g1 = jnp.where(p[22] >= 1.0, 1.0, 0.0)
        g2 = jnp.where(p[22] >= 2.0, 1.0, 0.0)
        lp = p[21] * (jnp.arcsinh(z) + g1 * (ug ** 3) / 6.0 + g2 * 0.175 * (ug ** 5))

        return sign, J + lp

    return single


def build(instance):
    single = make_single(instance)

    def apply_fn(params, x):
        p = {k: jnp.asarray(v, dtype=jnp.float64) for k, v in params.items()}
        return jax.vmap(lambda xi: single(p, xi))(x)

    return apply_fn
