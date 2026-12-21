# Apache-2.0. Spin-resolved O(N^2) periodic m>=1 three-body Jastrow features for unpolarized 2D HEG (square cell).
# Extends features3.py (physics4/three_body_jastrow, Apache-2.0). Electrons 0..n_up-1 are spin up, the rest spin down.
#   g_w(r) = exp(-r^2/(2 w^2)) (1 - r^2/Lc^2)^3 for r < Lc = L/2, else 0 ;  z_ij = g_w(r_ij) ((dx_ij + i dy_ij)/w)^m
#   Z_i^par  = sum_{j!=i, s_j = s_i} z_ij      Z_i^anti = sum_{j, s_j != s_i} z_ij
#   Spp = -(1/N) sum_i [ |Z_i^par|^2  - sum_{j!=i, s_j=s_i} |z_ij|^2 ]     (centre + 2 same-spin neighbours)
#   Saa = -(1/N) sum_i [ |Z_i^anti|^2 - sum_{s_j!=s_i}      |z_ij|^2 ]     (centre + 2 opposite-spin neighbours)
#   Spa = -(2/N) sum_i Re( Z_i^par conj(Z_i^anti) )                        (centre + 1 same + 1 opposite; no diagonal)
#   Spp + Saa + Spa = S_{m,w} of features3.py identically.
import numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
MS = (1, 2, 3, 4, 6)
WS = (1.2, 2.0, 3.0)
CH = ('Spp', 'Saa', 'Spa')
def names_blind(): return [f'S_m{m}_w{w}' for w in WS for m in MS]
def names_spin(): return [f'{c}_m{m}_w{w}' for w in WS for m in MS for c in CH]
def names(): return names_blind() + names_spin()
def make(n, n_up, L, rs, ms=MS, ws=WS):
    Lc = L / 2; off = ~np.eye(n, dtype=bool); OFF = jnp.asarray(off)
    spin = np.array([0] * n_up + [1] * (n - n_up))
    SAME = jnp.asarray(spin[:, None] == spin[None, :]); DIFF = jnp.asarray(spin[:, None] != spin[None, :])
    wv = [w * rs for w in ws]
    def F(x):
        r = x.reshape(n, 2); d = r[:, None, :] - r[None, :, :]; d = d - L * jnp.round(d / L)
        r2 = jnp.sum(d ** 2, -1)
        cut = jnp.where(OFF & (r2 < Lc ** 2), (1 - r2 / Lc ** 2) ** 3, 0.0)
        z = d[..., 0] + 1j * d[..., 1]
        blind, spinr = [], []
        for w in wv:
            g = jnp.exp(-r2 / (2 * w * w)) * cut
            zw = z / w; p = zw.copy(); pw = {1: p}
            for m in range(2, max(ms) + 1): p = p * zw; pw[m] = p
            for m in ms:
                t = g * pw[m]
                Zi = jnp.sum(t, 1)
                blind.append(-(jnp.sum(jnp.abs(Zi) ** 2) - jnp.sum(jnp.abs(t) ** 2)) / n)
                tp = jnp.where(SAME, t, 0.0); ta = jnp.where(DIFF, t, 0.0)
                Zp = jnp.sum(tp, 1); Za = jnp.sum(ta, 1)
                spinr.append(-(jnp.sum(jnp.abs(Zp) ** 2) - jnp.sum(jnp.abs(tp) ** 2)) / n)
                spinr.append(-(jnp.sum(jnp.abs(Za) ** 2) - jnp.sum(jnp.abs(ta) ** 2)) / n)
                spinr.append(-2.0 * jnp.sum(jnp.real(Zp * jnp.conj(Za))) / n)
        return jnp.concatenate([jnp.stack(blind), jnp.stack(spinr)])
    def per(x):
        f = F(x); df = jax.jacrev(F)(x)
        def hd(i):
            e = jnp.zeros_like(x).at[i].set(1.0)
            return jax.jvp(lambda y: jax.jvp(F, (y,), (e,))[1], (x,), (e,))[1]
        lap = jnp.sum(jax.lax.map(hd, jnp.arange(x.shape[0])), 0)
        return f, df, lap
    return F, per
