"""Projected pair state times a second-order factor of its own local energy (polynomial branch weighted by POLY), for S = 1/2 magnets (one spin per site, total S^z = 0).

    psi(x) = det f(up sites, down sites)                                   (host; f is an N x N table)
    Psi(x) = psi(x) exp(a G) (1 + (1 - a) (G + s' u^2)),    G = -t u + s' (W - w),    s' = s / (1 + (R / 100000 q)^2)
    u = E_L(x) - m,    E_L = (H psi)(x) / psi(x),    W = (H^2 psi)(x) / psi(x) - E_L(x)^2
    a = 1 / (1 + (R/q)^2 + ((W-w)/k)^2),    R = sum over bonds of (J r / 2)^2,    r = psi(x with the bond exchanged) / psi(x)

H = sum K_ij S_i.S_j over pairs, S.S units.  Everything comes from one matrix inverse and a few matrix products per configuration.
--state jax:state.py:build --params state.npz      (arrays f, K, t, m, q, s, w, k)"""
import os
import jax
import jax.numpy as jnp


POLY = float(os.environ.get('POLY', '1.0'))   # weight of the polynomial (Lanczos) branch; 1 is the plain second-order factor


def build(instance):
    n = int(instance["n_sites"]) // 2

    def one(p, x):
        f, K = p["f"], p["K"]
        up, dn = jnp.nonzero(x > 0, size=n)[0], jnp.nonzero(x < 0, size=n)[0]
        D, Fu, Fd = f[up][:, dn], f[up][:, up], f[dn][:, dn]
        lu, piv = jax.scipy.linalg.lu_factor(D)
        d = jnp.diagonal(lu)
        odd = jnp.sum(piv != jnp.arange(n)) + jnp.sum(d < 0) + jnp.sum(up)          # sign of the determinant and of the site order
        logabs = jnp.sum(jnp.log(jnp.abs(d)))
        B = jax.scipy.linalg.lu_solve((lu, piv), jnp.eye(n))
        # blocks M[a, b], rows down sites, columns up sites; -P is psi(exchanged) / psi
        X = Fd @ B
        M = jnp.stack([jnp.stack([X, f[dn][:, up] - X @ Fu]), jnp.stack([-B, B @ Fu])])
        P = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
        kk, kd, ku, xf = K[dn][:, up], K[dn][:, dn], K[up][:, up], x.astype(f.dtype)
        g = -0.5 * kk
        h = g * P                                                                   # off-diagonal terms of E_L, one per pair
        field = K @ xf
        E = jnp.sum(h) + 0.125 * xf @ field
        R = jnp.sum(h * h)
        # W = sum_b h_b [E_L(x_b) - E_L(x)], written without dividing by P
        C = g * jnp.stack([jnp.stack([M[1, 1], -M[1, 0]]), jnp.stack([-M[0, 1], M[0, 0]])])
        Y = jnp.einsum("abqp,acqi->bcpi", C, M)                                     # the sums over pairs of bonds are traces
        Z = g.T @ P
        W = jnp.sum(Z * Z.T) - jnp.sum(Y * jnp.transpose(Y, (1, 0, 3, 2)))
        diag = -0.5 * (field[up][None, :] - field[dn][:, None] + 2 * kk)
        W = W + jnp.sum(g * (P * diag + 0.5 * (kd @ P + P @ ku) - 0.5 * kk))
        u = E - p["m"]
        v = W - p["w"]
        a = 1.0 / (1.0 + (R / p["q"]) ** 2 + (v / p["k"]) ** 2)
        s = p["s"] / (1.0 + 1e-10 * (R / p["q"]) ** 2)
        G = -p["t"] * u + s * v
        F = 1.0 + (1.0 - a) * POLY * (G + s * u * u)
        odd = odd + (F < 0)
        return logabs + jnp.minimum(300.0, a * G) + jnp.log(jnp.abs(F)) + 1j * jnp.pi * (odd % 2)

    def apply_fn(p, x):                                                             # x: int8, (n_conf, N), entries +-1
        return jax.vmap(lambda xi: one(p, xi))(x)
    return apply_fn
