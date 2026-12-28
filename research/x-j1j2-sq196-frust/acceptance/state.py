"""Signed quadratic in H acting on a projected pair state for square 196.
The dense contraction follows ../code/entry/state.py. Evaluate on the zero
magnetization sector in FP64. Research adapter, including the conditioning
limitations of using the inverse host matrix near host nodes.
"""
import jax
import jax.numpy as jnp


def build(instance):
    if instance["instance_id"] != "J1J2/square_196_P_0.6":
        raise ValueError("wrong instance")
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
        # W = sum_b h_b [E_L(x_b) - E_L(x)], written without dividing by P
        C = g * jnp.stack([jnp.stack([M[1, 1], -M[1, 0]]), jnp.stack([-M[0, 1], M[0, 0]])])
        Y = jnp.einsum("abqp,acqi->bcpi", C, M)                                     # the sums over pairs of bonds are traces
        Z = g.T @ P
        W = jnp.sum(Z * Z.T) - jnp.sum(Y * jnp.transpose(Y, (1, 0, 3, 2)))
        diag = -0.5 * (field[up][None, :] - field[dn][:, None] + 2 * kk)
        W = W + jnp.sum(g * (P * diag + 0.5 * (kd @ P + P @ ku) - 0.5 * kk))
        u = E - p["m"]
        v = W - p["w"]
        F = 1.0 - p["t"] * u + p["s"] * (v + u * u)
        odd = odd + (F < 0)
        return logabs + jnp.log(jnp.abs(F)) + 1j * jnp.pi * (odd % 2)

    return jax.vmap(one, in_axes=(None, 0))
