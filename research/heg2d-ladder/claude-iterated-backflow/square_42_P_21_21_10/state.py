# Apache-2.0. Prepared by an AI system, not checked by a person.
"""Iterated backflow with three-electron features, momentum-dependent orbitals and pair excitations, two-dimensional
electron gas, square cell, no twist.

psi = exp(U) det_up[phi_k] det_dn[phi_k] (1 + sum_o c_o sum_{(h,p;h',p') in o} R^up_hp R^dn_h'p'),  X = x + xi^0(x) + xi^1(x + xi^0) + ...
Each stage builds, from the current coordinates, scalar, vector and quadrupole sums over the other electrons with
learned radial weights (even in r, zero beyond half the cell). A small tanh layer of their rotation invariants gives a
bounded amplitude per electron and scales the vector sums into the displacement, whose length is capped smoothly. Pair Jastrow, plane-wave Jastrow and
plane-wave backflow are added at the first stage. The contact slopes (1 for unlike, 1/3 for like spins, per bohr) sit in
one fixed pair term on the bare coordinates; every other function is even in r, so they are exact.
Orbitals: phi_k(i) = A_k(i) exp(i k.X_i + i theta_k(i)). A_k and theta_k are linear in the tanh features, the vector sums and the
quadrupole sums of all stages, with weights that depend on |k| only. R = M^-1 M_virtual replaces an occupied by an empty plane wave. The
excitations lift one up and one down electron into the next NVIRT shells, at most GAP units of (2 pi/L)^2 above the ground state, conserve
momentum and carry one number per symmetry class o (cell symmetries and spin exchange).
Lengths are in units of rs. build(instance) -> f(params, x) -> (sign, log|psi|)."""
import numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
H_KNOT, W_KNOT = 0.7, 0.6
NVIRT, GAP = 4, 16
X_CAP = 0.9      # rs: one stage moves no electron further than this; ordinary moves are 0.1 to 0.6


def _grid():
    m = np.stack(np.meshgrid(np.arange(-9, 10), np.arange(-9, 10), indexing='ij'), -1).reshape(-1, 2)
    return m, (m ** 2).sum(1)


def _half(g):
    return g[0] > 0 or (g[0] == 0 and g[1] > 0)


def _shells(L, ns):
    m, m2 = _grid()
    v = sorted(set(m2.tolist()) - {0})[:ns]
    out = [(g, s) for s, w in enumerate(v) for g in m[m2 == w] if _half(g)]
    return 2 * np.pi / L * np.array([g for g, _ in out], float).reshape(-1, 2), np.array([s for _, s in out], int)


def _occupied(ns, L):
    m, m2 = _grid()
    o = np.argsort(m2, kind='stable')
    m, m2 = m[o][:ns], m2[o]
    assert m2[ns] > m2[ns - 1], 'closed shells only'
    return 2 * np.pi / L * np.array([g for g in m if _half(g)], float)


def _excitations(ns):
    """(h, p, h', p', class, weight) for up h->p and down h'->p', and the orbital lists"""
    n2 = lambda v: v[0] ** 2 + v[1] ** 2
    g = sorted(((a, b) for a in range(-8, 9) for b in range(-8, 9)), key=n2)
    occ = g[:ns]
    levels = sorted({n2(v) for v in g if n2(v) > n2(occ[-1])})[:NVIRT]
    vir = [v for v in g if n2(v) in levels]
    ops = [lambda v, a=a, b=b, s=s: ((a * v[1], b * v[0]) if s else (a * v[0], b * v[1])) for a in (1, -1) for b in (1, -1) for s in (0, 1)]
    classes = {}
    for i, h in enumerate(occ):
        for j, k in enumerate(occ):
            for a, p in enumerate(vir):
                r = (h[0] + k[0] - p[0], h[1] + k[1] - p[1])
                if r in vir and n2(p) + n2(r) - n2(h) - n2(k) <= GAP:
                    key = min(min((f(h), f(p), f(k), f(r)), (f(k), f(r), f(h), f(p))) for f in ops)
                    classes.setdefault(key, []).append((i, a, j, vir.index(r)))
    rows = [q + (o, len(classes[key]) ** -0.5) for o, key in enumerate(sorted(classes)) for q in classes[key]]
    return occ, vir, np.array([q[:5] for q in rows], int).T, np.array([q[5] for q in rows])


def _to_waves(vs):
    """C with exp(i v.x) = sum_p (1, cos, sin)_p C[p, v] ; the columns cos, sin run over the half set"""
    half = [v for v in vs if v > (0, 0)]
    z, m = int((0, 0) in vs), len(half)
    c = np.zeros((len(vs), len(vs)), complex)
    for j, v in enumerate(vs):
        if v == (0, 0):
            c[0, j] = 1
        else:
            s = 1 if v > (0, 0) else -1
            i = half.index((s * v[0], s * v[1]))
            c[z + i, j], c[z + m + i, j] = 1, 1j * s
    return np.array(half, float), c


def build(instance):
    q = instance['params']
    nup, n, rs = int(q['N_up']), int(q['N_up']) + int(q['N_dn']), float(q['rs'])
    L = float(np.sqrt(np.pi * n))
    CUSP_F = float(2.4 / np.sqrt(rs)), float(1.5 / np.sqrt(rs))      # range of the contact term
    Lc = L / 2
    sp = np.array([0] * nup + [1] * (n - nup))
    same = sp[:, None] == sp[None]
    off = jnp.asarray(~np.eye(n, dtype=bool))
    ms, mo = jnp.asarray((same & ~np.eye(n, dtype=bool)).astype(float)), jnp.asarray((~same).astype(float))
    assert n == 2 * nup, 'unpolarized only'
    occ, vir, (eh, ep, fh, fp, cls), wex = _excitations(nup)
    ko, co = _to_waves(occ)
    kv, cv = _to_waves(vir)
    lev = sorted({v[0] ** 2 + v[1] ** 2 for v in occ})
    shell = np.array([lev.index(int(v @ v)) - 1 for v in ko])        # the constant orbital has no factor
    ko, kv, ci = jnp.asarray(2 * np.pi / L * ko), jnp.asarray(2 * np.pi / L * kv), np.linalg.inv(co)
    qd, qo = ko[:, 0] ** 2 - ko[:, 1] ** 2, 2 * ko[:, 0] * ko[:, 1]

    offd = off.astype(float)
    up = jnp.asarray(sp == 0)[:, None]

    def by_spin(a):
        # sums over like-spin and over unlike-spin partners
        a, b = a[:, :nup].sum(1), a[:, nup:].sum(1)
        return jnp.where(up, a, b), jnp.where(up, b, a)

    def app(a, w):
        return a[0] @ w[0] + a[1] @ w[1]

    def single(p, x):
        X, U, hprev, feats = x.reshape(n, 2) / rs, 0., None, []
        layers = sum(k.startswith('ws') for k in p)
        K = p['u'].shape[1]
        G, gi = _shells(L, p['pw'].shape[0])
        G = jnp.asarray(G)
        for l in range(layers):
            d = X[:, None] - X[None]
            d = d - L * jax.lax.stop_gradient(jnp.round(d / L))
            r2 = jnp.where(off, jnp.sum(d * d, -1), 1.)
            r = jnp.sqrt(r2)
            cut = jnp.maximum(1 - r2 / Lc ** 2, 0.) ** 3
            c = jnp.arange(K) * H_KNOT
            # exp(-(r-c)^2/2w^2) + exp(-(r+c)^2/2w^2), written as one product
            env = cut * offd * jnp.exp(-r2 / (2 * W_KNOT ** 2))
            t = jnp.exp(r[..., None] * (c / W_KNOT ** 2))
            B = env[..., None] * (t + 1 / t) * jnp.exp(-c ** 2 / (2 * W_KNOT ** 2))
            xi = 0.
            if l == 0:
                U = U - 0.5 * jnp.sum(cut * (ms * rs / 3 * CUSP_F[0] * jnp.exp(-r / CUSP_F[0]) + mo * rs * CUSP_F[1] * jnp.exp(-r / CUSP_F[1])))
                ph = X @ G.T
                C, S = jnp.cos(ph), jnp.sin(ph)
                rc, rd = C.sum(0), S.sum(0)
                U = U + jnp.sum(p['pw'][gi] * (rc ** 2 + rd ** 2)) / n
                xi = (S * rc - C * rd) @ (G * (p['pwb'][gi] / n)[:, None])
            u = p['u' if l == 0 else f'u{l}']
            s0 = by_spin(B)
            U = U + 0.5 * (jnp.sum(s0[0] @ u[0]) + jnp.sum(s0[1] @ u[1]))

            def contr(T):
                return by_spin(B * T[..., None])
            vx, vy = contr(d[..., 0]), contr(d[..., 1])
            ta, tb = contr(d[..., 0] ** 2 - d[..., 1] ** 2), contr(2 * d[..., 0] * d[..., 1])
            ss = app(s0, p[f'ws{l}'])
            V = jnp.stack([app(vx, p[f'wv{l}']), app(vy, p[f'wv{l}'])], -1)
            T = jnp.stack([app(ta, p[f'wt{l}']), app(tb, p[f'wt{l}'])], -1)
            qv = jnp.sum((p[f'P{l}'] @ V) * (p[f'Q{l}'] @ V), -1)
            qt = jnp.sum((p[f'Pt{l}'] @ T) * (p[f'Qt{l}'] @ T), -1)
            a, b, t = p[f'X1{l}'] @ V, p[f'X2{l}'] @ V, p[f'X3{l}'] @ T
            qx = t[..., 0] * (a[..., 0] * b[..., 0] - a[..., 1] * b[..., 1]) + t[..., 1] * (a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0])
            z = jnp.concatenate([ss, qv, qt, qx] + ([hprev] if l else []), -1)
            h = jnp.tanh(z @ p[f'W{l}'].T + p[f'b{l}'])
            U = U + jnp.sum(h @ p[f'uh{l}'])
            eta = p[f'eta{l}'][..., None]
            xi = xi + jnp.concatenate([app(vx, eta), app(vy, eta)], -1)
            xi = xi + jnp.einsum('nv,nvb->nb', h @ p[f'cv{l}'].T, V)
            tt = jnp.einsum('vt,ntb->nvb', p[f'ct{l}'], T)
            xi = xi + jnp.stack([jnp.sum(tt[..., 0] * V[..., 0] + tt[..., 1] * V[..., 1], 1),
                                 jnp.sum(tt[..., 1] * V[..., 0] - tt[..., 0] * V[..., 1], 1)], -1)
            s2 = jnp.sum(xi * xi, -1, keepdims=True) / X_CAP ** 2
            X, hprev = X + xi * (1 + s2 * s2) ** -0.25, h
            feats.append((h, V, T))
        h, V, T = (jnp.concatenate([f[i] for f in feats], 1) for i in range(3))
        wh, wv, wt = (p[k][shell].T for k in ('hm', 'hv', 'ht'))
        A = 1 + h @ wh + (T[..., 0] @ wt) * qd + (T[..., 1] @ wt) * qo
        ph = X @ ko.T + (V[..., 0] @ wv) * ko[:, 0] + (V[..., 1] @ wv) * ko[:, 1]
        M = jnp.concatenate([jnp.ones((n, 1)), A * jnp.cos(ph), A * jnp.sin(ph)], 1)
        ph = X @ kv.T
        N = jnp.concatenate([jnp.cos(ph), jnp.sin(ph)], 1)
        sign, logabs, R = 1., U, []
        for t in (slice(0, nup), slice(nup, n)):
            s, la = jnp.linalg.slogdet(M[t])
            sign, logabs = sign * s, logabs + la
            r = jnp.linalg.solve(M[t], N[t])
            a, b = ci.real @ r, ci.imag @ r
            R.append((a @ cv.real - b @ cv.imag, a @ cv.imag + b @ cv.real))      # real and imaginary part, plane waves
        ex = 1 + jnp.sum(p['ud'][cls] * wex * (R[0][0][eh, ep] * R[1][0][fh, fp] - R[0][1][eh, ep] * R[1][1][fh, fp]))
        return sign * jnp.sign(ex), logabs + jnp.log(jnp.abs(ex))

    def apply_fn(params, x):
        params = {k: jnp.asarray(v) for k, v in params.items()}
        return jax.vmap(lambda y: single(params, y))(x)

    return apply_fn
