# Apache-2.0. Explicit, node-safe, O(N^2) spin-resolved spherical-harmonic (l >= 1)
# three-body Jastrow features for the 3D homogeneous electron gas (HEG3D, simple-cubic cell of side L).
#
# Short-range-damped radial envelope (pure function of r^2: C^inf at r=0, C^2 at Lc=L/2):
#   g_w(r) = (1 - exp(-r^2 / (2 r0^2)))^2 * exp(-r^2 / (2 w^2)) * (1 - r^2 / Lc^2)^3  for r < Lc, else 0
# with r0 = 0.30 * Lc and w = w_frac * Lc, w_frac in (0.55, 0.75, 0.95).
#
# For each (wf, l), splits neighbor solid-harmonic sums into same-spin (Zp) and opposite-spin (Za):
#   S_pp = -(sum_i |Zp_i|^2 - sum_{i,j same} |t_{ij}|^2) / n   (uuu, ddd triplets)
#   S_aa = -(sum_i |Za_i|^2 - sum_{i,j diff} |t_{ij}|^2) / n   (udd, duu triplets)
#   S_pa = -2 * sum_i (Zp_i . Za_i) / n                        (uud, ddu triplets)
# Exact identity: S_blind = S_pp + S_aa + S_pa.
# Hierarchical basis (36 features = 12 blind + 12 diff1 + 12 diff2):
#   S_blind = S_pp + S_aa + S_pa
#   S_diff1 = S_pp - S_aa
#   S_diff2 = S_pp + S_aa - S_pa
import math
import numpy as np
import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

LS = (1, 2, 3, 4)
W_FRAC = (0.55, 0.75, 0.95)
R0_FRAC = 0.30


def blind_names(ls=LS, w_frac=W_FRAC):
    return [f"S_l{l}_wf{wf}" for wf in w_frac for l in ls]


def hier_names(ls=LS, w_frac=W_FRAC):
    bn = blind_names(ls, w_frac)
    return (
        [nm.replace("S_", "Sblind_") for nm in bn]
        + [nm.replace("S_", "Sdiff1_") for nm in bn]
        + [nm.replace("S_", "Sdiff2_") for nm in bn]
    )


def _legendre_poly_coeffs(l):
    out = []
    denom = float(1 << l)
    for k in range(l // 2 + 1):
        c = ((-1) ** k) * math.comb(l, k) * math.comb(2 * l - 2 * k, l) / denom
        out.append((l - 2 * k, c))
    return out


def _solid_harmonic_spec(l):
    base = _legendre_poly_coeffs(l)
    specs = []
    for m in range(l + 1):
        terms = []
        for p, c in base:
            if p >= m:
                deriv = math.perm(p, m)
                z_pow = p - m
                r2_pow = (l - m - z_pow) // 2
                terms.append((z_pow, r2_pow, c * deriv))
        norm = 1.0 if m == 0 else math.sqrt(2.0 * math.factorial(l - m) / math.factorial(l + m))
        specs.append((m, norm, terms))
    return specs


def eval_solid_harmonics(u, ls=LS):
    x, y, z = u[..., 0], u[..., 1], u[..., 2]
    r2 = x * x + y * y + z * z
    max_l = max(ls)

    z_pows = [jnp.ones_like(z)]
    r2_pows = [jnp.ones_like(r2)]
    for k in range(1, max_l + 1):
        z_pows.append(z_pows[-1] * z)
        r2_pows.append(r2_pows[-1] * r2)

    Cm = [jnp.ones_like(x)]
    Sm = [jnp.zeros_like(x)]
    for m in range(1, max_l + 1):
        cp, sp = Cm[-1], Sm[-1]
        Cm.append(x * cp - y * sp)
        Sm.append(y * cp + x * sp)

    res = {}
    for l in ls:
        comps = []
        for m, norm, terms in _solid_harmonic_spec(l):
            Q = jnp.zeros_like(z)
            for zp, rp, coeff in terms:
                Q = Q + coeff * z_pows[zp] * r2_pows[rp]
            if m == 0:
                comps.append(Q)
            else:
                nQ = norm * Q
                comps.append(nQ * Cm[m])
                comps.append(nQ * Sm[m])
        res[l] = jnp.stack(comps, axis=-1)
    return res


def make(n, n_up, L, rs, ls=LS, w_frac=W_FRAC, r0_frac=R0_FRAC, spin_resolved=True):
    """Return (F, per) in hierarchical basis [S_blind, S_diff1, S_diff2] (or [S_blind] if spin_resolved=False)."""
    Lc = L / 2.0
    Lc2 = Lc * Lc
    r0 = float(r0_frac) * Lc
    r0_2 = 2.0 * r0 * r0
    off = jnp.asarray(~np.eye(n, dtype=bool))
    spin = np.array([0] * int(n_up) + [1] * (int(n) - int(n_up)))
    same = jnp.asarray((spin[:, None] == spin[None, :]) & (~np.eye(n, dtype=bool)))
    diff = jnp.asarray(spin[:, None] != spin[None, :])
    wv = [float(wf) * Lc for wf in w_frac]

    def F(x):
        r = x.reshape(n, 3)
        d = r[:, None, :] - r[None, :, :]
        d = d - L * jnp.round(d / L)
        r2 = jnp.sum(d * d, axis=-1)
        damp = (1.0 - jnp.exp(-r2 / r0_2)) ** 2 if r0_frac > 0 else 1.0
        cut = jnp.where(off & (r2 < Lc2), damp * ((1.0 - r2 / Lc2) ** 3), 0.0)
        u0 = d / Lc
        R0 = eval_solid_harmonics(u0, ls=ls)
        sb_list, sd1_list, sd2_list = [], [], []
        for wf, w in zip(w_frac, wv):
            g = jnp.exp(-r2 / (2.0 * w * w)) * cut
            for l in ls:
                scale = (1.0 / float(wf)) ** l
                t = (g * scale)[..., None] * R0[l]
                if not spin_resolved:
                    Zi = jnp.sum(t, axis=1)
                    sb_list.append(-(jnp.sum(Zi * Zi) - jnp.sum(t * t)) / n)
                else:
                    tp = jnp.where(same[..., None], t, 0.0)
                    ta = jnp.where(diff[..., None], t, 0.0)
                    Zp = jnp.sum(tp, axis=1)
                    Za = jnp.sum(ta, axis=1)
                    spp = -(jnp.sum(Zp * Zp) - jnp.sum(tp * tp)) / n
                    saa = -(jnp.sum(Za * Za) - jnp.sum(ta * ta)) / n
                    spa = -2.0 * jnp.sum(Zp * Za) / n
                    sb_list.append(spp + saa + spa)
                    sd1_list.append(spp - saa)
                    sd2_list.append(spp + saa - spa)
        if not spin_resolved:
            return jnp.stack(sb_list)
        return jnp.stack(sb_list + sd1_list + sd2_list)

    def per(x):
        f = F(x)
        df = jax.jacrev(F)(x)

        def hd(i):
            e = jnp.zeros_like(x).at[i].set(1.0)
            return jax.jvp(lambda y: jax.jvp(F, (y,), (e,))[1], (x,), (e,))[1]

        lap = jnp.sum(jax.lax.map(hd, jnp.arange(x.shape[0])), axis=0)
        return f, df, lap

    return F, per
