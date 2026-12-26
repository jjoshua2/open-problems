"""Projected pair state times a factor of its own local energy, for S = 1/2 Heisenberg models (one spin per site, total S^z = 0).

    psi(x)  = det f(up sites, down sites)                                   (host; f is a symmetric N x N table)
    Psi(x)  = psi(x) exp(-t a u) (1 - t (1 - a) u)
    u = E_L(x) - m,   E_L = (H psi)(x) / psi(x),   a = 1 / (1 + (R/q)^2),   R = sum over bonds of (J r_b / 2)^2,   r_b = psi(x with bond b exchanged) / psi(x)

Everything comes from one matrix inverse per configuration.  Energies in S.S units (H = sum_b S_i.S_j).
--state jax:state.py:build --params state.npz      (arrays f, bonds, t, m, q)"""
import jax
import jax.numpy as jnp


def build(instance):
    n = int(instance["n_sites"]) // 2

    def one(p, x):
        f, bi, bj = p["f"], p["bonds"][:, 0], p["bonds"][:, 1]
        up, dn = jnp.nonzero(x > 0, size=n)[0], jnp.nonzero(x < 0, size=n)[0]
        D = f[up][:, dn]
        lu, piv = jax.scipy.linalg.lu_factor(D)
        d = jnp.diagonal(lu)
        odd = jnp.sum(piv != jnp.arange(n)) + jnp.sum(d < 0) + jnp.sum(up)          # sign of the determinant and of the site order
        logabs = jnp.sum(jnp.log(jnp.abs(d)))
        B = jax.scipy.linalg.lu_solve((lu, piv), jnp.eye(n))
        X, Y = f[dn][:, dn] @ B, B @ f[up][:, up]                                   # down site x up electron, down electron x up site
        W = X * Y + B * (D.T - X @ f[up][:, up])                                    # -psi(p, q exchanged) / psi, rows q (down), columns p (up)
        pos = jnp.zeros(2 * n, int).at[up].set(jnp.arange(n)).at[dn].set(jnp.arange(n))
        anti = x[bi] != x[bj]
        iu, jd = jnp.where(x[bi] > 0, bi, bj), jnp.where(x[bi] > 0, bj, bi)
        h = jnp.where(anti, -0.5 * W[pos[jd], pos[iu]], 0.0)
        u = jnp.sum(h + jnp.where(anti, -0.25, 0.25)) - p["m"]
        a = 1.0 / (1.0 + (jnp.sum(h * h) / p["q"]) ** 2)
        g = 1.0 - p["t"] * (1.0 - a) * u
        odd = odd + (g < 0)
        return logabs - p["t"] * a * u + jnp.log(jnp.abs(g)) + 1j * jnp.pi * (odd % 2)

    def apply_fn(p, x):                                                             # x: int8, (n_conf, N), entries +-1
        return jax.vmap(lambda xi: one(p, xi))(x)
    return apply_fn
