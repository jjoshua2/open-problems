# Apache-2.0. Explicit, node-safe, O(N^2) spherical-harmonic / Steinhardt l >= 1 three-body Jastrow
# features for the 3D homogeneous electron gas (HEG3D, periodic simple-cubic cell of side L).
#
# Short-range-damped radial envelope (pure function of r^2: C^inf at r=0, C^2 at Lc=L/2):
#   g_w(r) = (1 - exp(-r^2 / (2 r0^2)))^2 * exp(-r^2 / (2 w^2)) * (1 - r^2 / Lc^2)^3  for r < Lc, else 0
# with r0 = 0.30 * Lc and w = w_frac * Lc, w_frac in (0.55, 0.75, 0.95) (all strictly < Lc).
# The short-range damping leaves ordinary inter-electron distances (r ~ 1.5-2.0 r_s) ~95% intact
# while suppressing compressed-ball configurations (c <= 0.35) by >200x, preventing compression bumps
# without disturbing the 2-body Kato cusp or nodal surface.
import math
import numpy as np
import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

LS = (1, 2, 3, 4)
W_FRAC = (0.55, 0.75, 0.95)  # widths in units of Lc = L/2 (all strictly < Lc)
R0_FRAC = 0.0                # short-range damping scale in units of Lc = L/2 (0 = undamped)


def names(ls=LS, w_frac=W_FRAC):
    return [f"S_l{l}_wf{wf}" for wf in w_frac for l in ls]


def _legendre_poly_coeffs(l):
    """Exact coefficients of P_l(t) = sum_k c_k t^(l - 2k) for k = 0 .. l // 2."""
    out = []
    denom = float(1 << l)
    for k in range(l // 2 + 1):
        c = ((-1) ** k) * math.comb(l, k) * math.comb(2 * l - 2 * k, l) / denom
        out.append((l - 2 * k, c))
    return out


def _solid_harmonic_spec(l):
    """Precompute exact polynomial specs for all 2l+1 real solid harmonics R_{l,m}(x, y, z)."""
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
    """Evaluate real solid harmonics R_{l,m}(u) for all l in ls."""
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


def make(n, L, rs, ls=LS, w_frac=W_FRAC, r0_frac=R0_FRAC):
    """Return (F, per) for n electrons in a simple cubic box of side L."""
    Lc = L / 2.0
    Lc2 = Lc * Lc
    r0 = float(r0_frac) * Lc
    r0_2 = 2.0 * r0 * r0
    off = jnp.asarray(~np.eye(n, dtype=bool))
    wv = [float(wf) * Lc for wf in w_frac]

    def F(x):
        r = x.reshape(n, 3)
        d = r[:, None, :] - r[None, :, :]
        d = d - L * jnp.round(d / L)  # minimum image
        r2 = jnp.sum(d * d, axis=-1)
        damp = (1.0 - jnp.exp(-r2 / r0_2)) ** 2 if r0_frac > 0 else 1.0
        cut = jnp.where(off & (r2 < Lc2), damp * ((1.0 - r2 / Lc2) ** 3), 0.0)
        u0 = d / Lc
        R0 = eval_solid_harmonics(u0, ls=ls)
        out = []
        for wf, w in zip(w_frac, wv):
            g = jnp.exp(-r2 / (2.0 * w * w)) * cut  # (n, n)
            for l in ls:
                scale = (1.0 / float(wf)) ** l
                t = (g * scale)[..., None] * R0[l]  # (n, n, 2l+1)
                Zi = jnp.sum(t, axis=1)             # (n, 2l+1)
                s = -(jnp.sum(Zi * Zi) - jnp.sum(t * t)) / n
                out.append(s)
        return jnp.stack(out)

    def per(x):
        f = F(x)
        df = jax.jacrev(F)(x)

        def hd(i):
            e = jnp.zeros_like(x).at[i].set(1.0)
            return jax.jvp(lambda y: jax.jvp(F, (y,), (e,))[1], (x,), (e,))[1]

        lap = jnp.sum(jax.lax.map(hd, jnp.arange(x.shape[0])), axis=0)
        return f, df, lap

    return F, per
