# SPDX-License-Identifier: Apache-2.0
"""Refit of a size-transferred layer state: Slater-Jastrow-backflow for the 2D electron gas, square cell, any closed shell.

Transferred Slater-Jastrow-backflow base, eight Euler steps of the displacement field D, an amplitude layer and the
radial contact term. The numbers of the layer are parameters:
  layer = (strength of the soft Coulomb term P, strength of the displacement cost, strength of the wavelength term F)
  wmix  = strengths of the core terms W(s) with s = WP[j] * tau
  tri   = 78 strengths of a bounded three-electron term, sum_i U_i^c . U_i^d, from Gaussian neighbour vectors of six widths
          for same and opposite spin, each U = V / sqrt(1 + |V|^2 / 4)
  tcap  = limit c of the three-electron exponent w_i of each electron, which enters as c tanh(w_i / c)
  prof  = wavelength profile: 1 is x, 0 is x - x^2/3, with x = (q rs)^2 / 4
  cell  = (N_up, N_dn, rs) this parameter file was fitted for
build(instance) -> apply_fn(params, x), x float64 (batch, 2N) bohr, returns (sign, log|psi|). Requires JAX x64.
"""
import numpy as np
import jax
import jax.numpy as jnp

N_U = 8      # polynomial terms in u (per spin channel)
N_ETA = 8    # polynomial terms in eta (per spin channel)
N_P = 8      # shells of G in the plane-wave Jastrow (charge and spin)


def geometry(instance):
    if instance["model"] != "HEG2D" or instance["lattice"] != "square":
        raise ValueError("this state is written for HEG2D on the square cell")
    p = instance["params"]
    if p.get("twist", "Gamma") != "Gamma":
        raise ValueError("Gamma twist only")
    n_up, n_dn, rs = int(p["N_up"]), int(p["N_dn"]), float(p["rs"])
    L = np.sqrt((n_up + n_dn) * np.pi) * rs
    return n_up, n_dn, L


def _closed_shell(ns, L):
    """The ns lowest |k|^2 of 2 pi / L * Z^2 as (k0 present, half-set of +-k pairs)."""
    m = np.array([(a, b) for a in range(-8, 9) for b in range(-8, 9)])
    e = np.sum(m ** 2, 1)
    order = np.lexsort((m[:, 1], m[:, 0], e))
    m, e = m[order], e[order]
    if ns and ns < len(e) and e[ns] == e[ns - 1]:
        raise ValueError(f"{ns} electrons do not fill a closed shell")
    occ = m[:ns]
    half = [v for v in occ if (v[0] > 0) or (v[0] == 0 and v[1] > 0)]
    has0 = any((v == 0).all() for v in occ)
    assert has0 + 2 * len(half) == ns
    return np.array(half, dtype=float).reshape(-1, 2) * (2 * np.pi / L)


def _g_shells(L, n_shells):
    m = np.array([(a, b) for a in range(-6, 7) for b in range(-6, 7)])
    e = np.sum(m ** 2, 1)
    shells = sorted(set(e[e > 0].tolist()))[:n_shells]
    G = [m[e == s] * (2 * np.pi / L) for s in shells]
    return G


# Range of the starting Jastrow, in units of sqrt(rs): read off the optimised u at rs = 5 and 10 (N = 26).
F_ANTI, F_PAR = 1.5, 2.4


def _u_start(gamma, F, Lc):
    """Free coefficients of u closest (least squares, 2D measure) to -gamma F exp(-r / F).

    With all coefficients zero the cusp term alone gives u = gamma r (1 - r / Lc)^3, which peaks at Lc / 4 with
    height ~ 0.1 gamma Lc: an attraction on the scale of the cell that grows like rs sqrt(N) and makes the
    electrons clump at low density. The target is repulsive and saturates on the scale of rs instead.
    """
    t = np.linspace(0.0, 1.0, 2001)
    c3 = Lc ** 3 * (t - 1) ** 3
    cols = [c3 * (1 + 3 * t)] + [c3 * t ** l for l in range(2, N_U + 1)]      # a_0, then b_l = a_l Lc^l
    rhs = -gamma * F * np.exp(-t * Lc / F) + gamma * Lc * (t - 1) ** 3 * t
    w = np.sqrt(t)
    sol = np.linalg.lstsq(np.stack(cols, 1) * w[:, None], rhs * w, rcond=None)[0]
    return np.concatenate([sol[:1], sol[1:] / Lc ** np.arange(2, N_U + 1)])


def init_params(instance):
    _, _, L = geometry(instance)
    s = np.sqrt(float(instance["params"]["rs"]))
    return {
        "u_par": _u_start(1.0 / 3.0, F_PAR * s, L / 2), "u_anti": _u_start(1.0, F_ANTI * s, L / 2),
        "eta_par": np.zeros(N_ETA), "eta_anti": np.zeros(N_ETA),
        "p": np.zeros(N_P), "ps": np.zeros(N_P), "w": np.zeros(1),
    }


def extend(params):
    """Pad a state.py parameter set (4 shells, no spin terms) to this state's shape."""
    q = {k: np.asarray(v) for k, v in params.items()}
    p = np.zeros(N_P); p[:len(q["p"])] = q["p"]; q["p"] = p
    q.setdefault("ps", np.zeros(N_P)); q.setdefault("w", np.zeros(1))
    if len(q["ps"]) < N_P:
        ps = np.zeros(N_P); ps[:len(q["ps"])] = q["ps"]; q["ps"] = ps
    return q


def base_build(instance):
    n_up, n_dn, L = geometry(instance)
    n = n_up + n_dn
    Lc = None  # set per-params cutoff in single()
    k_up = jnp.asarray(_closed_shell(n_up, L))
    k_dn = jnp.asarray(_closed_shell(n_dn, L))
    G = [jnp.asarray(g) for g in _g_shells(L, N_P)]
    spin = np.array([0] * n_up + [1] * n_dn)
    iu = np.triu_indices(n, 1)
    I, J_ = jnp.asarray(iu[0]), jnp.asarray(iu[1])
    same_p = spin[iu[0]] == spin[iu[1]]
    samej = jnp.asarray(same_p)
    sz = jnp.asarray(np.where(spin == 0, 1.0, -1.0))

    def horner_cut(r, C, Lc):
        # (r - Lc)^3 sum_l C[:, l] r^l for r < Lc, else 0; C is (pairs, terms), constant in x
        val = C[:, -1]
        for l in range(C.shape[1] - 2, -1, -1):
            val = val * r + C[:, l]
        return jnp.where(r < Lc, (r - Lc) ** 3 * val, 0.0)

    def u_coeffs(free, gamma, Lc):
        a0 = free[0]
        a1 = (3 * Lc ** 2 * a0 - gamma) / Lc ** 3
        return jnp.concatenate([free[:1], a1[None], free[1:]])

    def orbitals(y, k):
        ph = y @ k.T
        return jnp.concatenate([jnp.ones((y.shape[0], 1)), jnp.cos(ph), jnp.sin(ph)], axis=1)

    def single(params, x):
        r = x.reshape(n, 2)
        dp = r[I] - r[J_]
        dp = dp - L * jnp.round(dp / L)                             # minimum image, pairs i < j
        dist = jnp.sqrt(jnp.sum(dp ** 2, -1))
        Lc = params["cutoff"]
        Cu = jnp.where(samej[:, None], u_coeffs(params["u_par"], 1.0 / 3.0, Lc)[None, :], u_coeffs(params["u_anti"], 1.0, Lc)[None, :])
        J = jnp.sum(horner_cut(dist, Cu, Lc))
        # sum_{i<j} cos(G.d_ij) = (|rho_G|^2 - n) / 2 and sum_{i<j} s_i s_j cos(G.d_ij) = (|rho^s_G|^2 - n) / 2: O(n G), not O(n^2 G)
        for s, g in enumerate(G):
            ph = r @ g.T; co = jnp.cos(ph); si = jnp.sin(ph)
            c_all = 0.5 * (jnp.sum(jnp.sum(co, 0) ** 2 + jnp.sum(si, 0) ** 2) - n * g.shape[0])
            c_spin = 0.5 * (jnp.sum(jnp.sum(sz[:, None] * co, 0) ** 2 + jnp.sum(sz[:, None] * si, 0) ** 2) - n * g.shape[0])
            J = J + params["p"][s] * c_all + params["ps"][s] * c_spin
        Ce = jnp.where(samej[:, None], params["eta_par"][None, :], params["eta_anti"][None, :])
        e = horner_cut(dist, Ce, Lc)[:, None] * dp                      # eta_ij d_ij for i < j
        F = jnp.zeros((n, 2)).at[I].add(e).at[J_].add(-e)
        y = r + F
        w = 0.5 * params["w"][0] * jnp.sum(F * F, axis=1)
        tail = jnp.maximum(w - 4., 0.)
        J = J + jnp.sum(w - tail + tail / jnp.sqrt(1. + (tail / 4.) ** 2))
        sign, logabs = 1.0, J
        for ys, ks in ((y[:n_up], k_up), (y[n_up:], k_dn)):
            if ys.shape[0] == 0:
                continue
            s, l = jnp.linalg.slogdet(orbitals(ys, ks))
            sign, logabs = sign * s, logabs + l
        return sign, logabs

    def apply_fn(params, x):
        params = {k: jnp.asarray(v) for k, v in params.items()}
        params["p"] = jnp.pad(params["p"], (0, 8 - params["p"].size))
        params.setdefault("ps", jnp.zeros(8))
        params.setdefault("w", jnp.zeros(1))
        return jax.vmap(lambda xi: single(params, xi))(x)

    return apply_fn



from scipy.special import erfc as erfc_np, erfcx as _erfcx
# erf and erfc from a Chebyshev fit of log(exp(z^2) erfc(z) (1 + z/2)) in t = 2 / (2 + z): accurate to 1e-15 for all z >= 0,
# much faster than the incomplete gamma functions, and free of the erf operation, which the verifier's export rejects.
def _cheb(m=30):
    y = np.cos(np.pi * (np.arange(200) + .5) / 200)
    z = 4 / (y + 1) - 2
    return np.polynomial.chebyshev.chebfit(y, np.log(_erfcx(z) * (1 + z / 2)), m)
_CO = _cheb()
def erfc(z):   # z >= 0
    t = 2 / (2 + z)
    y = 2 * t - 1
    a, b = 0., 0.
    for c in _CO[:0:-1]:
        a, b = 2 * y * a - b + c, a
    return t * jnp.exp(-z * z + y * a - b + _CO[0])
def erf(z):    # z >= 0
    return 1 - erfc(z)

def _field_fn(n, rs):
    rate = n / 26
    beta = jnp.array([.65, 1., 1.6, 2.5, 4., 6.5])
    speed = jnp.array([0.5575843751195566, 1.1811846438141482, 1.6684659968201365,
                       1.5747183074902131, 0.15245053304233658, -2.512054280256325])
    def D(x):
        X = x.reshape(n, 2).T
        d = X[:, :, None] - X[:, None, :]                           # all ordered pairs: twice the work, but no scatter
        d = d - jnp.round(d)
        e = d - jnp.where(d > 0, 1., -1.)                           # two nearest images; the next is below 1e-15
        out = 0.
        for b in range(6):
            a = 4 * jnp.pi**2 * rate * beta[b]
            f, g = jnp.exp(-a * d * d), jnp.exp(-a * e * e)
            A, B = d * f + e * g, f + g
            out = out + speed[b] * jnp.stack([jnp.sum(A[0] * B[1], 1), jnp.sum(A[1] * B[0], 1)], -1)
        return (-jnp.pi / 156 * out).ravel()
    return D

def build(instance):
    p = instance['params']
    base = base_build(instance)
    nu, nd, rs = int(p['N_up']), int(p['N_dn']), float(p['rs'])
    n = nu + nd
    L = rs * np.sqrt(np.pi * n)
    tau50 = np.pi * 26 * 50**2 / (2 * 5382.305237705831)
    t = tau50 * (rs / 50) ** 1.5
    alpha = L / (4 * np.sqrt(t))
    D = _field_fn(n, rs)
    i, k = np.triu_indices(n, 1)
    images = jnp.array([(a, b) for a in range(-2, 3) for b in range(-2, 3) if a or b], dtype=float)
    modes = np.array([(a, b) for a in range(8) for b in range(-7, 8) if a or b > 0])
    hn = np.linalg.norm(modes, axis=1)
    weights = jnp.asarray(erfc_np(np.pi * hn / 3.5) / hn)
    # Flat-profile wavelength correction: W + sum_q coeff(q)*(q2/4-q4/48)*(rho2-n)
    WP = np.array([1., 1.25, 1.5, 2., 2.5, 3., 3.5, 4., 5., 7.])
    v = np.array([(a, b) for a in range(33) for b in range(-32, 33) if a or b > 0], dtype=float)
    gnorm = 2 * np.pi * np.linalg.norm(v, axis=1) / L
    q2 = (gnorm * rs) ** 2
    coeff = -t * 2 * np.pi / (L * L * gnorm) * erfc_np(2 * np.sqrt(t) * gnorm) * np.exp(-q2 / 4)
    wgt = coeff * q2 / 4
    cut = coeff * q2 ** 2 / 48
    keep = np.abs(wgt) + np.abs(cut) > 1.e-11
    v, wgt, cut = jnp.asarray(v[keep]), jnp.asarray(wgt[keep]), jnp.asarray(cut[keep])
    beta = np.array([.65, 1., 1.6, 2.5, 4., 6.5])
    same = jnp.asarray((np.arange(n)[i] < nu) == (np.arange(n)[k] < nu), dtype=float)
    tc, td = np.triu_indices(12)
    def three(q, tri, tcap):
        d = q[i] - q[k]
        d = d - jnp.round(d)
        r = jnp.stack([d, d - jnp.where(d > 0, 1., -1.)], -1)
        g = jnp.exp(-4 * jnp.pi**2 * (n / 26) * jnp.asarray(beta)[:, None, None, None] * r[None]**2)
        e = L / rs * (g * r[None]).sum(-1) * g.sum(-1)[:, :, ::-1]                       # (6, pairs, 2)
        ch = jnp.stack([e * same[None, :, None], e * (1 - same)[None, :, None]], 1).reshape(12, -1, 2)
        V = jnp.zeros((n, 12, 2)).at[i].add(ch.swapaxes(0, 1)).at[k].add(-ch.swapaxes(0, 1))
        U = V / jnp.sqrt(1 + jnp.sum(V * V, -1, keepdims=True) / 4)
        G = jnp.sum(U[:, tc] * U[:, td], -1)
        w = G @ tri                                                                      # one exponent per electron
        return jnp.sum(tcap * jnp.tanh(w / tcap))
    def log_change(q, params):  # q fractional (n,2), pre-transport
        z = q[i] - q[k]
        d = L * jnp.linalg.norm(z - jnp.round(z), axis=1)
        ref = erf(d / (4 * jnp.sqrt(t)))
        W = 0.
        for j, wp in enumerate(WP):
            W = W - params['wmix'][j] * wp * t * jnp.sum((erf(d / (4 * jnp.sqrt(wp * t))) - ref) / d)
        phase = 2 * jnp.pi * q @ v.T
        return W + params['layer'][2] * ((wgt - (1 - params['prof']) * cut) @ (jnp.cos(phase).sum(0) ** 2 + jnp.sin(phase).sum(0) ** 2 - n)) + three(q, params['tri'], params['tcap'])
    def radial(x):  # quarter radial, gamma=1/3 polarized; x bohr batch
        z = x.reshape(-1, n, 2)
        d = L / np.pi * jnp.linalg.norm(jnp.sin(np.pi * (z[:, i] - z[:, k]) / L), axis=-1)
        gamma = jnp.asarray(np.where((i < nu) == (k < nu), 1/3, 1.))
        return jnp.sum(gamma * d * jnp.exp(-(4 * d / rs) ** 2), axis=1)
    def amplitude(x, layer):
        y = x.reshape(n, 2)
        d = y[i] - y[k]
        d = d - jnp.round(d)
        sep = jnp.linalg.norm(d, axis=1)
        rim = jnp.linalg.norm(d[:, None, :] + images[None, :, :], axis=2)
        real = jnp.sum((erf(alpha * sep) - erf(3.5 * sep)) / sep) + jnp.sum(erfc(3.5 * rim) / rim)
        phase = 2 * jnp.pi * (y @ modes.T)
        rho2 = jnp.cos(phase).sum(0) ** 2 + jnp.sin(phase).sum(0) ** 2
        P = -t * (real + weights @ (rho2 - n)) / L
        g = D(x)
        return layer[0] * P - L**2 / (2 * t) * (g @ g) * layer[1]
    def forward(x):
        return jax.lax.fori_loop(0, 8, lambda _, z: z + D(z) / 8, x)
    @jax.custom_jvp
    def recover(y):
        def invert(_, target):
            def step(state):
                m, x, _ = state
                z = target - D(x) / 8
                return m + 1, z, jnp.max(jnp.abs(z - x))
            def more(state):
                return (state[0] < 160) & (state[2] > 2e-15)
            _, x, err = jax.lax.while_loop(more, step, (0, target, jnp.array(1., dtype=y.dtype)))
            return jnp.where(err < 1e-12, x, jnp.nan)
        return jax.lax.fori_loop(0, 8, invert, y)
    @recover.defjvp
    def derivative(primals, tangents):
        x = recover(primals[0])
        J = jax.lax.stop_gradient(jax.jacfwd(forward)(jax.lax.stop_gradient(x)))
        return x, jax.lax.custom_linear_solve(lambda v: jax.jvp(forward, (x,), (v,))[1], tangents[0], lambda _, r: jnp.linalg.solve(J, r), lambda _, r: jnp.linalg.solve(J.T, r))
    names = ('u_par', 'u_anti', 'eta_par', 'eta_anti', 'p', 'ps', 'cutoff')
    def apply(params, y):
        params = {a: jnp.asarray(b) for a, b in params.items()}
        x = jax.vmap(recover)(y / L)
        sign, l = base({a: params[a] for a in names}, x * L)
        l = l + jax.vmap(lambda q: log_change(q.reshape(n, 2), params))(x) - radial(x * L) + jax.vmap(lambda q: amplitude(q, params['layer']))(x) + radial(y)
        return sign, l
    return apply
