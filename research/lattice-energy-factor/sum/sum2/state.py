"""Sum of versions of one projected pair state times a second-order factor of the sum's own local energy, for S = 1/2 magnets (one spin per site, total S^z = 0).

    phi(x) = det f(up sites, down sites), both lists sorted, times (-1)^(sum of the up sites)      (f is an N x N table)
    Psi(x) = sum_g phi(x o g),   (x o g)_i = x_{g(i)}                                               (g: site permutations that are symmetries of H; a row of -1 - g(i) also turns every spin over, that is f(i, j) -> f(j, i))
    state  = Psi exp(a G) (1 + (1 - a) (G + s' u^2)),    G = -t u + s' (W - w),    s' = s / (1 + (R / 100000 q)^2)
    u = E - m,    E = (H Psi)(x) / Psi(x) = sum_g p_g E_g,    W = (H^2 Psi)(x) / Psi(x) - E^2 = sum_g p_g (W_g + E_g^2) - E^2,    p_g = phi(x o g) / Psi(x)
    a = 1 / (1 + (R/q)^2 + ((W - w)/k)^2),    R = (sum_g phi_g^2 R_g / sum_g phi_g^2) (sum_g |phi_g| / Psi)^2

E_g, W_g and R_g are those of one version: E_L, (H^2 phi)/phi - E_L^2, and the sum over bonds of (J r / 2)^2 with r = phi(x with the bond exchanged) / phi(x).
H = sum K_ij S_i.S_j over pairs, S.S units.
--state jax:state.py:build --params state.npz      (arrays f, K, G (versions x sites), t, m, q, s, w, k)"""
import jax
import jax.numpy as jnp


def build(instance):
    n = int(instance["n_sites"]) // 2

    def version(f, K, x):
        """log|phi|, sign, E_g, R_g, W_g of one pair state at one configuration"""
        up, dn = jnp.nonzero(x > 0, size=n)[0], jnp.nonzero(x < 0, size=n)[0]
        D, Fu, Fd = f[up][:, dn], f[up][:, up], f[dn][:, dn]
        lu, piv = jax.scipy.linalg.lu_factor(D)
        d = jnp.diagonal(lu)
        odd = jnp.sum(piv != jnp.arange(n)) + jnp.sum(d < 0) + jnp.sum(up)
        logabs = jnp.sum(jnp.log(jnp.abs(d)))
        B = jax.scipy.linalg.lu_solve((lu, piv), jnp.eye(n))
        # blocks M[a, b], rows down sites, columns up sites; -P is phi(exchanged) / phi
        X = Fd @ B
        M = jnp.stack([jnp.stack([X, f[dn][:, up] - X @ Fu]), jnp.stack([-B, B @ Fu])])
        P = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
        kk, kd, ku, xf = K[dn][:, up], K[dn][:, dn], K[up][:, up], x.astype(f.dtype)
        g = -0.5 * kk
        h = g * P                                                                   # off-diagonal terms of E_g, one per pair
        field = K @ xf
        E = jnp.sum(h) + 0.125 * xf @ field
        R = jnp.sum(h * h)
        # W_g = sum_b h_b [E_g(x_b) - E_g(x)], written without dividing by P; the sums over pairs of bonds are traces
        C = g * jnp.stack([jnp.stack([M[1, 1], -M[1, 0]]), jnp.stack([-M[0, 1], M[0, 0]])])
        Y = jnp.einsum("abqp,acqi->bcpi", C, M)
        Z = g.T @ P
        W = jnp.sum(Z * Z.T) - jnp.sum(Y * jnp.transpose(Y, (1, 0, 3, 2)))
        diag = -0.5 * (field[up][None, :] - field[dn][:, None] + 2 * kk)
        W = W + jnp.sum(g * (P * diag + 0.5 * (kd @ P + P @ ku) - 0.5 * kk))
        return logabs, 1.0 - 2.0 * (odd % 2), E, R, W

    def one(p, x):
        l, sg, E, R, W = jax.vmap(lambda g: version(jnp.where(g[0] < 0, p["f"].T, p["f"]), p["K"], x[jnp.where(g < 0, -1 - g, g)]))(p["G"].astype(jnp.int32))
        top = jax.lax.stop_gradient(jnp.max(l))
        phi = sg * jnp.exp(l - top)
        Psi, total, square = jnp.sum(phi), jnp.sum(jnp.abs(phi)), jnp.sum(phi * phi)
        e = jnp.sum(phi * E) / Psi
        r = jnp.sum(phi * phi * R) / square * (total / Psi) ** 2
        u = e - p["m"]
        v = jnp.sum(phi * (W + E * E)) / Psi - e * e - p["w"]
        a = 1.0 / (1.0 + (r / p["q"]) ** 2 + (v / p["k"]) ** 2)
        s = p["s"] / (1.0 + 1e-10 * (r / p["q"]) ** 2)
        G = -p["t"] * u + s * v
        F = 1.0 + (1.0 - a) * (G + s * u * u)
        odd = (Psi < 0).astype(jnp.int32) + (F < 0)
        return top + jnp.log(jnp.abs(Psi)) + jnp.minimum(300.0, a * G) + jnp.log(jnp.abs(F)) + 1j * jnp.pi * (odd % 2)

    def apply_fn(p, x):                                                             # x: int8, (n_conf, N), entries +-1
        return jax.vmap(lambda xi: one(p, xi))(x)
    return apply_fn
