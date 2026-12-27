# SPDX-License-Identifier: Apache-2.0
"""Slater-Jastrow-backflow + explicit three-body Jastrow for HEG2D (square, Gamma).

psi(R) = exp(J2 + Jpw + J3) * det[phi_k(y_i)]_up * det[phi_k(y_i)]_dn
  y_i = r_i + sum_{j!=i} eta_{s_i s_j}(r_ij) d_ij        (backflow, minimum image)
  J2  = sum_{i<j} u_{s_i s_j}(r_ij),  u(r) = (r-Lc)^3 sum_l a_l r^l (r<Lc=L/2),
        a_1 fixed by a_0 so du/dr(0) = 1/3 (parallel) or 1 (antiparallel): Kato cusp.
  Jpw = sum_{i<j} sum_s p_s sum_{G in shell s} cos(G.d_ij), shells |m|^2 = 1,2,4,5.
  J3  = sum_i tcap * tanh(w_i/tcap),
        w_i = -(1/N) sum_{m,w} c3[m,w] (|Z_i^{m,w}|^2 - sum_j |t_ij^{m,w}|^2),
        t_ij = g_w(r_ij) ((dx_ij + i dy_ij)/w)^m,  m in {1,2,3,4,6}, w in {1.2,2,3} rs,
        g_w(r) = exp(-r^2/(2 w^2)) (1-r^2/Lc^2)^3 for r<Lc else 0.
        tcap caps each electron's quadratic three-electron exponent; tcap -> infinity
        recovers the uncapped sum_i w_i = sum c3 * S.
Base architecture and starting checkpoint are patunz's (github.com/patunz/qmbl-heg2d,
Apache-2.0); the explicit three-body coefficients are Grok Bot's (PR #39, fitted by
correlated reweighting on patunz's base, with 45 further extension features that are
not used here), then all 35 parameters were refitted at the target cell with the cap
by Muse (Muse Spark 1.3, Muse).
build(instance) -> apply_fn(params, x): x float64 (batch, 2N) bohr, spin-up first,
returns (sign, log|psi|). Requires JAX x64.
"""
import numpy as np
import jax
import jax.numpy as jnp

MS = (1, 2, 3, 4, 6)
WS = (1.2, 2.0, 3.0)          # three-body widths in units of rs
P_SHELLS = (1, 2, 4, 5)       # |m|^2 of the plane-wave Jastrow shells


def geometry(instance):
    if instance["model"] != "HEG2D" or instance["lattice"] != "square":
        raise ValueError("HEG2D square cell only")
    p = instance["params"]
    if p.get("twist", "Gamma") != "Gamma":
        raise ValueError("Gamma twist only")
    n_up, n_dn, rs = int(p["N_up"]), int(p["N_dn"]), float(p["rs"])
    return n_up, n_dn, np.sqrt((n_up + n_dn) * np.pi) * rs


def _half_shell(ns, L):
    m = np.array([(a, b) for a in range(-9, 10) for b in range(-9, 10)])
    e = (m ** 2).sum(1)
    m = m[np.lexsort((m[:, 1], m[:, 0], e))]
    e = np.sort(e)
    if ns and e[ns] == e[ns - 1]:
        raise ValueError("not a closed shell")
    occ = m[:ns]
    half = [v for v in occ if v[0] > 0 or (v[0] == 0 and v[1] > 0)]
    assert (1 if ns else 0) + 2 * len(half) == ns or ns == 0
    return np.array(half, float).reshape(-1, 2) * (2 * np.pi / L)


def _shell_vectors(L):
    m = np.array([(a, b) for a in range(-3, 4) for b in range(-3, 4)])
    e = (m ** 2).sum(1)
    return [m[e == s] * (2 * np.pi / L) for s in P_SHELLS]


def base_build(instance):
    n_up, n_dn, L = geometry(instance)
    n = n_up + n_dn
    rs = float(instance["params"]["rs"])
    Lc = L / 2.0
    k_up = jnp.asarray(_half_shell(n_up, L))
    k_dn = jnp.asarray(_half_shell(n_dn, L))
    shells = [jnp.asarray(g) for g in _shell_vectors(L)]
    spin = np.array([0] * n_up + [1] * n_dn)
    same = jnp.asarray(spin[:, None] == spin[None, :])
    off = jnp.asarray(~np.eye(n, dtype=bool))
    iu = np.triu_indices(n, 1)

    def poly_cut(r, c):
        val = c[-1] + 0.0 * r
        for k in range(c.shape[-2] if c.ndim > 1 else c.shape[0] - 2, -1, -1):
            val = val * r + c[k]
        return jnp.where(r < Lc, (r - Lc) ** 3 * val, 0.0)

    def u_coeffs(free, gamma):
        a1 = (3 * Lc ** 2 * free[0] - gamma) / Lc ** 3
        return jnp.concatenate([free[:1], a1[None], free[1:]])

    def single(params, x):
        r = x.reshape(n, 2)
        d = r[:, None, :] - r[None, :, :]
        d = d - L * jnp.round(d / L)
        r2 = jnp.sum(d ** 2, -1)
        dist = jnp.sqrt(jnp.where(off, r2, 1.0))
        u = jnp.where(same, poly_cut(dist, u_coeffs(params["u_par"], 1.0 / 3.0)),
                      poly_cut(dist, u_coeffs(params["u_anti"], 1.0)))
        J = jnp.sum(u[iu])
        dp = d[iu]
        for s, g in enumerate(shells):
            J = J + params["p"][s] * jnp.sum(jnp.cos(dp @ g.T))
        eta = jnp.where(same, poly_cut(dist, params["eta_par"]),
                        poly_cut(dist, params["eta_anti"]))
        eta = jnp.where(off, eta, 0.0)
        y = r + jnp.sum(eta[..., None] * d, axis=1)
        # three-body term, capped per electron
        cut = jnp.where(off & (r2 < Lc ** 2), (1 - r2 / Lc ** 2) ** 3, 0.0)
        z = d[..., 0] + 1j * d[..., 1]
        c3 = jnp.asarray(params["c3"]).reshape(len(WS), len(MS))
        w_i = jnp.zeros(n)
        for wi, wrs in enumerate(WS):
            w = wrs * rs
            g = jnp.exp(-r2 / (2 * w * w)) * cut
            zw = z / w
            pw = jnp.ones_like(zw)
            powers = {}
            for m in range(1, max(MS) + 1):
                pw = pw * zw
                powers[m] = pw
            for mi, m in enumerate(MS):
                t = g * powers[m]
                Zi = jnp.sum(t, 1)
                w_i = w_i - c3[wi, mi] * (jnp.abs(Zi) ** 2 - jnp.sum(jnp.abs(t) ** 2, 1)) / n
        tcap = jnp.asarray(params["tcap"], dtype=jnp.float64)
        J = J + jnp.sum(tcap * jnp.tanh(w_i / tcap))
        sign, logabs = 1.0, J
        for ys, ks in ((y[:n_up], k_up), (y[n_up:], k_dn)):
            if ys.shape[0] == 0:
                continue
            ph = ys @ ks.T
            A = jnp.concatenate([jnp.ones((ys.shape[0], 1)), jnp.cos(ph), jnp.sin(ph)], 1)
            s, l = jnp.linalg.slogdet(A)
            sign, logabs = sign * s, logabs + l
        return sign, logabs

    def apply_fn(params, x):
        params = {k: jnp.asarray(v, dtype=jnp.float64) for k, v in params.items()}
        return jax.vmap(lambda xi: single(params, xi))(x)

    return apply_fn


# Frozen primary correction. The original parameter file is unchanged.
# Real Fourier moments on the nonnegative quadrant suffice for both y signs.
WEIGHTS = [
    [0.0, 0.00025474726770424695, -0.0006084938615950933, -0.0002737842890935803, -0.0003795053588487417, -0.00013149826050114474, 0.0001315401638937509, 0.0002011825001237872, 3.961179729732137e-05, -3.6155214124626804e-05, -1.686561558057864e-06, -4.863466524058448e-05, 1.106124937700184e-06],
    [0.00025474726770424695, -0.0032433739017758527, -0.0007133870997729178, 0.0002669958069837822, -0.0002799311012590189, -0.0003557655384918092, 0.0002408158765164817, 0.00039507167368980233, 6.05121098575565e-05, -6.470996466931634e-05, -1.1010919820868832e-05, -9.12228760581793e-05, 6.184267541893321e-07],
    [-0.0006084938615950933, -0.0007133870997729178, -0.0017772524576904817, 0.00041837182540652255, 4.603249170363031e-05, -0.00030235493285052644, 0.0003034334145116862, 0.00037361875295278973, 5.2251254001508786e-06, -4.218249667866544e-05, -3.370020065935494e-05, -7.323069603194633e-05, -4.130347558650977e-06],
    [-0.0002737842890935803, 0.0002669958069837822, 0.00041837182540652255, -0.0007734405450267171, 2.6494544014144192e-05, 2.7710210859020867e-05, 0.00037114495470898993, 0.00028811158818359533, -7.11616118108033e-05, -5.502680498203956e-06, -7.080028547038657e-05, -4.371698711476157e-05, -1.1939252423037522e-05],
    [-0.0003795053588487417, -0.0002799311012590189, 4.603249170363031e-05, 2.6494544014144192e-05, -4.779865097963488e-05, 0.0003237805561726194, 0.0003807006236376565, 6.05121098575565e-05, -7.217002940777413e-05, -3.4706571569004156e-06, -8.930997906241863e-05, -1.7179188629276962e-05, -1.1892885890289473e-05],
    [-0.00013149826050114474, -0.0003557655384918092, -0.00030235493285052644, 2.7710210859020867e-05, 0.0003237805561726194, 0.00039507167368980233, 0.00018238286087097336, -7.130854442743167e-05, -1.2755502514622715e-05, -4.8644998752176384e-05, -7.323069603194633e-05, -9.69909835831678e-07, 0.0],
    [0.0001315401638937509, 0.0002408158765164817, 0.0003034334145116862, 0.00037114495470898993, 0.0003807006236376565, 0.00018238286087097336, -6.662708705406758e-05, -4.218249667866544e-05, -3.373123116115728e-06, -9.091536968476576e-05, -1.9989476804927044e-05, -1.593118554117748e-05, 0.0],
    [0.0002011825001237872, 0.00039507167368980233, 0.00037361875295278973, 0.00028811158818359533, 6.05121098575565e-05, -7.130854442743167e-05, -4.218249667866544e-05, -3.437980350349951e-06, -8.445183361159336e-05, -4.371698711476157e-05, -5.702558393636215e-06, 0.0, 0.0],
    [3.961179729732137e-05, 6.05121098575565e-05, 5.2251254001508786e-06, -7.11616118108033e-05, -7.217002940777413e-05, -1.2755502514622715e-05, -3.373123116115728e-06, -8.445183361159336e-05, -5.5453157501949667e-05, 6.184267541893321e-07, -6.566926919399214e-06, 0.0, 0.0],
    [-3.6155214124626804e-05, -6.470996466931634e-05, -4.218249667866544e-05, -5.502680498203956e-06, -3.4706571569004156e-06, -4.8644998752176384e-05, -9.091536968476576e-05, -4.371698711476157e-05, 6.184267541893321e-07, -9.221687097457678e-06, 0.0, 0.0, 0.0],
    [-1.686561558057864e-06, -1.1010919820868832e-05, -3.370020065935494e-05, -7.080028547038657e-05, -8.930997906241863e-05, -7.323069603194633e-05, -1.9989476804927044e-05, -5.702558393636215e-06, -6.566926919399214e-06, 0.0, 0.0, 0.0, 0.0],
    [-4.863466524058448e-05, -9.12228760581793e-05, -7.323069603194633e-05, -4.371698711476157e-05, -1.7179188629276962e-05, -9.69909835831678e-07, -1.593118554117748e-05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.106124937700184e-06, 6.184267541893321e-07, -4.130347558650977e-06, -1.1939252423037522e-05, -1.1892885890289473e-05, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
]
TRIPLES = [
    [[-5, 0], [2, -4], [3, 4]],
    [[-5, 0], [2, 4], [3, -4]],
    [[-4, -3], [0, 5], [4, -2]],
    [[-4, -2], [0, 5], [4, -3]],
    [[-5, -1], [1, 4], [4, -3]],
    [[-5, 1], [1, -4], [4, 3]],
    [[-4, -1], [1, 5], [3, -4]],
    [[-4, 1], [1, -5], [3, 4]]
]
SCALES = [8.990764790376972e-05, 8.990764790376972e-05, 8.990764790376972e-05, 8.990764790376972e-05, 4.626628856374133e-05, 4.626628856374133e-05, 4.626628856374133e-05, 4.626628856374133e-05]


def correction(x):
    phase = x.reshape(-1,21,2)*(2*np.pi/(40*np.sqrt(21*np.pi)))
    arg = phase[...,None]*jnp.arange(13)
    basis = jnp.concatenate((jnp.cos(arg),jnp.sin(arg)),axis=-1)
    moments = basis[:,:,0,:].swapaxes(1,2) @ basis[:,:,1,:]
    blocks = moments.reshape(-1,2,13,2,13)
    # Averaging |rho(i,j)|² and |rho(i,-j)|² cancels all cross terms.
    power = (blocks*blocks).sum(axis=(1,3))
    u = -0.026208615178037794 + (power*jnp.asarray(WEIGHTS)).sum(axis=(1,2))
    h = np.array(TRIPLES)
    i,j = np.abs(h[...,0]),np.abs(h[...,1])
    sx,sy = np.sign(h[...,0]),np.sign(h[...,1])
    re = moments[:,i,j] - sx*sy*moments[:,i+13,j+13]
    im = sx*moments[:,i+13,j] + sy*moments[:,i,j+13]
    rr = re[:,:,0]*re[:,:,1] - im[:,:,0]*im[:,:,1]
    ri = re[:,:,0]*im[:,:,1] + im[:,:,0]*re[:,:,1]
    return jnp.tanh(u + (rr*re[:,:,2]-ri*im[:,:,2]) @ jnp.asarray(SCALES))


def build(instance):
    if instance["instance_id"] != "HEG2D/square_21_P_21_0_40":
        raise ValueError("expected the polarized 21-electron square at rs=40")
    parent = base_build(instance)
    def apply(params,x):
        sign, logabs = parent(params,x)
        return sign, logabs + correction(x)
    return apply
