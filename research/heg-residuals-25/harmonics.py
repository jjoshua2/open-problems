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


# Fixed-node experiment for square_21_P_21_0_40 only. Smooth bounded
# symmetric multiplier. Each triad sums to zero, ensuring translation symmetry.
def correction(x):
    # All Fourier powers and the closed triples use these same 22 half-star modes.
    phase = x.reshape(-1,21,2)*(2*np.pi/(40*np.sqrt(21*np.pi)))
    a = jnp.cos(phase) + 1j*jnp.sin(phase)
    b = a*a
    c = b*a
    powers = jnp.stack((jnp.ones_like(a),a,b,c,b*b,b*c),-1)
    xx = powers[:,:,0,jnp.array([0, 4, 3, 3, 2, 2, 4, 4, 0, 3, 3, 4, 4, 5, 1, 1, 5, 5, 2, 2, 5, 5])]
    yy = powers[:,:,1,jnp.array([4, 0, 3, 3, 4, 4, 2, 2, 5, 4, 4, 3, 3, 0, 5, 5, 1, 1, 5, 5, 2, 2])]
    rho = (xx*(yy.real + 1j*yy.imag*jnp.array([1, 1, -1, 1, -1, 1, -1, 1, 1, -1, 1, -1, 1, 1, -1, 1, -1, 1, -1, 1, -1, 1]))).sum(1)
    re,im = rho.real,rho.imag
    # Include all repeated-particle subtractions in the quadratic coefficients.
    a = jnp.asarray([-0.0005268823383216232, -0.0005268823383216232, -0.0004469593548152757, -0.0004469593548152757, -1.2839294444127775e-05, -1.2839294444127775e-05, -1.2839294444127775e-05, -1.2839294444127775e-05, -0.00015743220192130627, -7.532114409232665e-05, -7.532114409232665e-05, -7.532114409232665e-05, -7.532114409232665e-05, -0.00015743220192130627, -0.00026705467474489995, -0.00026705467474489995, -0.00026705467474489995, -0.00026705467474489995, -0.0002597341473013231, -0.0002597341473013231, -0.0002597341473013231, -0.0002597341473013231])
    t = 0.09148884654972086 + (re*re+im*im) @ a
    h = jnp.asarray([[13, 4, 10], [13, 5, 9], [12, 8, 6], [7, 8, 11]])
    u = re[:,h]
    v = im[:,h]*jnp.asarray([[-1, 1, 1], [-1, 1, 1], [-1, 1, 1], [-1, 1, 1]])
    b = ((u[:,:,0]*u[:,:,1]-v[:,:,0]*v[:,:,1])*u[:,:,2]
         -(u[:,:,0]*v[:,:,1]+v[:,:,0]*u[:,:,1])*v[:,:,2])
    return jnp.tanh(t+8.211105782897963e-05*b.sum(1))


def build(instance):
    if instance["instance_id"] != "HEG2D/square_21_P_21_0_40":
        raise ValueError("expected the polarized 21-electron square at rs=40")
    original = base_build(instance)
    def apply(params,x):
        sign, logabs = original(params,x)
        return sign, logabs + correction(x)
    return apply
