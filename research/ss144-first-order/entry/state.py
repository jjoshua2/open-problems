"""Projected pair state times a first-order factor of its own local energy, for S = 1/2 magnets (one spin per site, total S^z = 0).

    psi(x) = det f(up sites, down sites)
    Psi(x) = psi(x) exp(-t a u) (1 - t (1 - a) u)
    u = E_L(x) - m,  a = 1 / (1 + (R/q)^2),  R = sum over bonds of (J r / 2)^2,  r = psi(x with the bond exchanged) / psi(x)

H = sum K_ij S_i.S_j over pairs, S.S units.
--state jax:state.py:build --params state.npz      (arrays f, K, t, m, q)"""
import jax
import jax.numpy as jnp


def build(instance):
    n = int(instance["n_sites"]) // 2

    def one(p, x):
        f, K = p["f"], p["K"]
        up, dn = jnp.nonzero(x > 0, size=n)[0], jnp.nonzero(x < 0, size=n)[0]
        D, Fu, Fd = f[up][:, dn], f[up][:, up], f[dn][:, dn]
        lu, piv = jax.scipy.linalg.lu_factor(D)
        d = jnp.diagonal(lu)
        odd = jnp.sum(piv != jnp.arange(n)) + jnp.sum(d < 0) + jnp.sum(up)
        logabs = jnp.sum(jnp.log(jnp.abs(d)))
        B = jax.scipy.linalg.lu_solve((lu, piv), jnp.eye(n))
        X = Fd @ B
        P = X * (B @ Fu) + (f[dn][:, up] - X @ Fu) * B
        xf = x.astype(f.dtype)
        h = -0.5 * K[dn][:, up] * P
        E = jnp.sum(h) + 0.125 * xf @ (K @ xf)
        R = jnp.sum(h * h)
        u = E - p["m"]
        a = 1.0 / (1.0 + (R / p["q"]) ** 2)
        F = 1.0 - p["t"] * (1.0 - a) * u
        odd = odd + (F < 0)
        return logabs - p["t"] * a * u + jnp.log(jnp.abs(F)) + 1j * jnp.pi * (odd % 2)

    def apply_fn(p, x):
        return jax.vmap(lambda xi: one(p, xi))(x)
    return apply_fn
