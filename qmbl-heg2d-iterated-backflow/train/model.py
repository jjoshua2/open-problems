"""Iterated backflow with three-electron features for the 2D electron gas, square cell, Gamma.
psi(): log|psi| and sign, plain JAX (what the verifier sees).
eloc(): the same state with a hand-written forward Laplacian (Gram-matrix form), for training.
Lengths inside are in units of rs."""
import os
import numpy as np, jax, jax.numpy as jnp
from collections import namedtuple
jax.config.update('jax_enable_x64', True)
Cfg = namedtuple('Cfg', 'n nup L rs K As Av At Mv Mt Mx H layers npw')

def make_cfg(nup=29, ndn=29, rs=5.0, K=8, As=6, Av=6, At=4, Mv=8, Mt=4, Mx=4, H=12, layers=2, npw=4):
    n = nup + ndn
    return Cfg(n, nup, float(np.sqrt(np.pi * n)), rs, K, As, Av, At, Mv, Mt, Mx, H, layers, npw)

def shells(L, nshell):
    m = np.stack(np.meshgrid(np.arange(-9, 10), np.arange(-9, 10), indexing='ij'), -1).reshape(-1, 2)
    m2 = (m ** 2).sum(1); vals = sorted(set(m2.tolist()) - {0})[:nshell]
    out, idx = [], []
    for s, v in enumerate(vals):
        for g in m[m2 == v]:
            if g[0] > 0 or (g[0] == 0 and g[1] > 0): out.append(g); idx.append(s)
    return 2 * np.pi / L * np.array(out, float).reshape(-1, 2), np.array(idx, int)

def closed_shell(ns, L):
    m = np.stack(np.meshgrid(np.arange(-9, 10), np.arange(-9, 10), indexing='ij'), -1).reshape(-1, 2)
    m2 = (m ** 2).sum(1); o = np.argsort(m2, kind='stable'); m, m2 = m[o][:ns], m2[o]
    assert m2[ns] > m2[ns - 1]
    k = np.array([g for g in m if g[0] > 0 or (g[0] == 0 and g[1] > 0)], float)
    assert 2 * len(k) + 1 == ns
    return 2 * np.pi / L * k

def init_params(c, seed=0, scale=0.02):
    r = np.random.default_rng(seed); p = {}
    p['u'] = np.zeros((2, c.K)); p['pw'] = np.zeros(c.npw); p['pwb'] = np.zeros(c.npw)
    for l in range(c.layers):
        nin = c.As + c.Mv + c.Mt + c.Mx + (c.H if l else 0)
        q = dict(ws=r.normal(size=(2, c.K, c.As)) * .3, wv=r.normal(size=(2, c.K, c.Av)) * .3, wt=r.normal(size=(2, c.K, c.At)) * .3,
                 P=r.normal(size=(c.Mv, c.Av)) * .5, Q=r.normal(size=(c.Mv, c.Av)) * .5,
                 Pt=r.normal(size=(c.Mt, c.At)) * .5, Qt=r.normal(size=(c.Mt, c.At)) * .5,
                 X1=r.normal(size=(c.Mx, c.Av)) * .5, X2=r.normal(size=(c.Mx, c.Av)) * .5, X3=r.normal(size=(c.Mx, c.At)) * .5,
                 W=r.normal(size=(c.H, nin)) * .5 / np.sqrt(nin), b=r.normal(size=c.H) * .5,
                 uh=r.normal(size=c.H) * .02, eta=np.zeros((2, c.K)), cv=r.normal(size=(c.Av, c.H)) * .005, ct=np.zeros((c.Av, c.At)))
        if l: q['u'] = np.zeros((2, c.K))
        for k, v in q.items(): p[f'{k}{l}'] = v
    return p

cuspF = lambda rs: (float(2.4 / np.sqrt(rs)), float(1.5 / np.sqrt(rs)))       # like, unlike, in rs

def radial(r, Lc, K):
    """even Gaussians with a smooth cutoff at half the cell: value, f'/r, f'' ; shapes r.shape+(K,)"""
    h = 0.7; w = 0.6; ck = jnp.arange(K, dtype=r.dtype) * h
    r = r[..., None]
    a = jnp.exp(-(r - ck) ** 2 / (2 * w * w)); b = jnp.exp(-(r + ck) ** 2 / (2 * w * w))
    g = a + b; g1 = (-(r - ck) * a - (r + ck) * b) / w ** 2
    g2 = (((r - ck) ** 2 / w ** 2 - 1) * a + ((r + ck) ** 2 / w ** 2 - 1) * b) / w ** 2
    s = jnp.maximum(1 - r * r / Lc ** 2, 0.); c0 = s ** 3; c1 = -6 * r / Lc ** 2 * s ** 2
    c2 = -6 / Lc ** 2 * s ** 2 + 24 * r * r / Lc ** 4 * s
    return g * c0, (g1 * c0 + g * c1) / r, g2 * c0 + 2 * g1 * c1 + g * c2

def radial0(r2, Lc, K):
    h = 0.7; w = 0.6; r = jnp.sqrt(r2)[..., None]; ck = jnp.arange(K, dtype=r.dtype) * h
    s = jnp.maximum(1 - r * r / Lc ** 2, 0.)
    return (jnp.exp(-(r - ck) ** 2 / (2 * w * w)) + jnp.exp(-(r + ck) ** 2 / (2 * w * w))) * s ** 3

def cuspf(r, F, gam, Lc):
    e = -gam * F * jnp.exp(-r / F); e1 = -e / F; e2 = e / F ** 2
    s = jnp.maximum(1 - r * r / Lc ** 2, 0.); c0 = s ** 3; c1 = -6 * r / Lc ** 2 * s ** 2
    c2 = -6 / Lc ** 2 * s ** 2 + 24 * r * r / Lc ** 4 * s
    return e * c0, (e1 * c0 + e * c1) / r, e2 * c0 + 2 * e1 * c1 + e * c2

XCAP = 0.9            # no electron is moved further than this (in rs) by one stage; ordinary moves are 0.1 to 0.6

def cap(xi):
    s_ = jnp.sum(xi * xi, -1, keepdims=True) / XCAP ** 2
    return xi * (1 + s_ * s_) ** -0.25

def cap3(xi):
    """cap() on a (value, jacobian, laplacian) triple of shapes (n,2) (n,2,D) (n,2)"""
    v, J, L_ = xi; c2 = XCAP ** 2; t = jnp.sum(v * v, 1) / c2; dt = 2 * jnp.einsum('na,nak->nk', v, J) / c2
    lt = 2 * (jnp.sum(v * L_, 1) + jnp.sum(J * J, (1, 2))) / c2; q = 1 + t * t
    f = q ** -0.25; f1 = -0.5 * t * q ** -1.25; f2 = -0.5 * q ** -1.25 + 1.25 * t * t * q ** -2.25
    df = f1[:, None] * dt; lf = f1 * lt + f2 * jnp.sum(dt * dt, 1)
    return v * f[:, None], J * f[:, None, None] + v[..., None] * df[:, None], L_ * f[:, None] + v * lf[:, None] + 2 * jnp.einsum('nak,nk->na', J, df)

class Model:
    def __init__(s, c, dt=jnp.float64):
        s.c = c; s.dt = dt; s.F = cuspF(c.rs); n = c.n; s.Lc = c.L / 2
        sp = np.array([0] * c.nup + [1] * (n - c.nup))
        s.same = jnp.asarray(sp[:, None] == sp[None]); s.off = jnp.asarray(~np.eye(n, dtype=bool))
        s.k = [jnp.asarray(closed_shell(c.nup, c.L), dt), jnp.asarray(closed_shell(n - c.nup, c.L), dt)]
        G, gi = shells(c.L, c.npw); s.G = jnp.asarray(G, dt); s.gi = jnp.asarray(gi)
        # indices of ordered pairs i != j grouped by spin relation, used as masks through weights
        s.ms = (s.same & s.off).astype(dt); s.mo = (~s.same).astype(dt)

    # ---------- plain value ----------
    def logpsi(s, p, x):
        c = s.c; n = c.n; x = x.reshape(n, 2) / c.rs
        X = x; U = 0.; hprev = None
        for l in range(c.layers):
            d = X[:, None] - X[None]; d = d - c.L * jax.lax.stop_gradient(jnp.round(d / c.L))
            r2 = jnp.sum(d * d, -1); r2 = jnp.where(s.off, r2, 1.)
            B = radial0(r2, s.Lc, c.K)                                       # n,n,K
            Bs = B * s.ms[..., None]; Bo = B * s.mo[..., None]
            if l == 0:
                r = jnp.sqrt(r2); cu = jnp.maximum(1 - r2 / s.Lc ** 2, 0.) ** 3
                U = U - 0.5 * jnp.sum(cu * (s.ms * c.rs / 3 * s.F[0] * jnp.exp(-r / s.F[0]) + s.mo * c.rs * s.F[1] * jnp.exp(-r / s.F[1])))
                ph = X @ s.G.T; C = jnp.cos(ph); S = jnp.sin(ph); rc = C.sum(0); rs_ = S.sum(0)
                U = U + jnp.sum(p['pw'][s.gi] * (rc ** 2 + rs_ ** 2)) / n
                xi = (S * rc - C * rs_) @ (s.G * (p['pwb'][s.gi] / n)[:, None])
            else: xi = 0.
            U = U + 0.5 * jnp.sum(Bs.sum((0, 1)) * p['u' if l == 0 else f'u{l}'][0] + Bo.sum((0, 1)) * p['u' if l == 0 else f'u{l}'][1])
            t1 = d[..., 0] ** 2 - d[..., 1] ** 2; t2 = 2 * d[..., 0] * d[..., 1]
            def contr(T): return jnp.einsum('ijk,ij->ik', Bs, T), jnp.einsum('ijk,ij->ik', Bo, T)
            s0 = Bs.sum(1), Bo.sum(1); vx = contr(d[..., 0]); vy = contr(d[..., 1]); ta = contr(t1); tb = contr(t2)
            app = lambda q, w: q[0] @ w[0] + q[1] @ w[1]
            ss = app(s0, p[f'ws{l}']); V = jnp.stack([app(vx, p[f'wv{l}']), app(vy, p[f'wv{l}'])], -1)       # n,Av,2
            T = jnp.stack([app(ta, p[f'wt{l}']), app(tb, p[f'wt{l}'])], -1)
            qv = jnp.sum((p[f'P{l}'] @ V) * (p[f'Q{l}'] @ V), -1); qt = jnp.sum((p[f'Pt{l}'] @ T) * (p[f'Qt{l}'] @ T), -1)
            a = p[f'X1{l}'] @ V; b = p[f'X2{l}'] @ V; t = p[f'X3{l}'] @ T
            qx = t[..., 0] * (a[..., 0] * b[..., 0] - a[..., 1] * b[..., 1]) + t[..., 1] * (a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0])
            z = [ss, qv, qt, qx] + ([hprev] if l else [])
            h = jnp.tanh(jnp.concatenate(z, -1) @ p[f'W{l}'].T + p[f'b{l}'])
            U = U + jnp.sum(h @ p[f'uh{l}'])
            xi = xi + jnp.stack([app(vx, p[f'eta{l}'][..., None])[:, 0], app(vy, p[f'eta{l}'][..., None])[:, 0]], -1)
            g = h @ p[f'cv{l}'].T                                              # n,Av
            tt = jnp.einsum('at,nta->nat' if False else 'vt,ntb->nvb', p[f'ct{l}'], T)      # n,Av,2 : tensor per vector channel
            xi = xi + jnp.einsum('nv,nvb->nb', g, V)
            xi = xi + jnp.stack([jnp.sum(tt[..., 0] * V[..., 0] + tt[..., 1] * V[..., 1], 1), jnp.sum(tt[..., 1] * V[..., 0] - tt[..., 0] * V[..., 1], 1)], -1)
            X = X + cap(xi); hprev = h
        sg, la = 1., U
        for Y, k in ((X[:c.nup], s.k[0]), (X[c.nup:], s.k[1])):
            ph = Y @ k.T
            a, b = jnp.linalg.slogdet(jnp.concatenate([jnp.ones((Y.shape[0], 1), s.dt), jnp.cos(ph), jnp.sin(ph)], 1))
            sg = sg * a; la = la + b
        return sg, la

    # ---------- value, gradient and Laplacian ----------
    def lap(s, p, x):
        """returns log|psi|, grad (2n,) and laplacian of log|psi| in units of 1/rs"""
        c = s.c; n = c.n; D = 2 * n; x = x.reshape(n, 2) / c.rs
        X = x; J = None; LX = jnp.zeros((n, 2)); U = 0.; gU = jnp.zeros(D); lU = 0.; hprev = None
        ii = jnp.arange(n)
        for l in range(c.layers):
            d = X[:, None] - X[None]; d = d - c.L * jnp.round(d / c.L)
            r2 = jnp.where(s.off, jnp.sum(d * d, -1), 1.); r = jnp.sqrt(r2)
            f0, f1, f2 = radial(r, s.Lc, c.K)                                    # f, f'/r, f''
            ff2 = (f2 - f1) / r2[..., None]                                       # Hess f = f1 I + ff2 d d
            sel = lambda f, w: jnp.where(s.same[..., None], f @ w[0], f @ w[1]) * s.off[..., None]
            # scalar channels: As + 1 (pair jastrow, weight 1/2) ; vector channels Av + 1 (eta)
            wu = p['u' if l == 0 else f'u{l}'] * 0.5
            Ws = jnp.concatenate([p[f'ws{l}'], wu[..., None]], -1); Wv = jnp.concatenate([p[f'wv{l}'], p[f'eta{l}'][..., None]], -1); Wt = p[f'wt{l}']
            ns_, nv, nt = c.As + 1, c.Av + 1, c.At
            Wall = jnp.concatenate([Ws, Wv, Wt], -1)
            a0 = sel(f0, Wall); a1 = sel(f1, Wall); a2 = sel(ff2, Wall)
            if l == 0:
                q = [jnp.where(s.same, u, v) * s.off * 0.5 for u, v in zip(cuspf(r, s.F[0], c.rs / 3, s.Lc), cuspf(r, s.F[1], c.rs, s.Lc))]
                k = c.As
                a0 = a0.at[..., k].add(q[0]); a1 = a1.at[..., k].add(q[1]); a2 = a2.at[..., k].add((q[2] - q[1]) / r2)
            dx, dy = d[..., 0:1], d[..., 1:2]
            def split(a): return a[..., :ns_], a[..., ns_:ns_ + nv], a[..., ns_ + nv:]
            s0, v0, t0 = split(a0); s1, v1, t1 = split(a1); s2, v2, t2 = split(a2)
            x2, y2, xy = dx * dx, dy * dy, dx * dy
            # value, gx, gy, hxx, hyy, hxy(sym) for each channel component
            q1, q2 = x2 - y2, 2 * xy
            val = jnp.concatenate([s0, v0 * dx, v0 * dy, t0 * q1, t0 * q2], -1)
            gx = jnp.concatenate([s1 * dx, v1 * x2 + v0, v1 * xy, t1 * dx * q1 + 2 * t0 * dx, t1 * dx * q2 + 2 * t0 * dy], -1)
            gy = jnp.concatenate([s1 * dy, v1 * xy, v1 * y2 + v0, t1 * dy * q1 - 2 * t0 * dy, t1 * dy * q2 + 2 * t0 * dx], -1)
            hxx = jnp.concatenate([s1 + s2 * x2, v2 * x2 * dx + 3 * v1 * dx, v2 * x2 * dy + v1 * dy,
                                   (t1 + t2 * x2) * q1 + 4 * t1 * x2 + 2 * t0, (t1 + t2 * x2) * q2 + 4 * t1 * xy], -1)
            hyy = jnp.concatenate([s1 + s2 * y2, v2 * y2 * dx + v1 * dx, v2 * y2 * dy + 3 * v1 * dy,
                                   (t1 + t2 * y2) * q1 - 4 * t1 * y2 - 2 * t0, (t1 + t2 * y2) * q2 + 4 * t1 * xy], -1)
            F = val.sum(1); C = F.shape[-1]                                       # n, C
            if l == 0:
                # J = identity: gradients sit in place, Gram terms collapse to 2 * laplacian
                Bm = -jnp.stack([gx, gy], -1)                                   # i, j, C, 2
                Bm = Bm.at[ii, ii].add(jnp.stack([gx.sum(1), gy.sum(1)], -1))
                JF = Bm.transpose(0, 2, 1, 3).reshape(n, C, D)
                LF = 2 * (hxx + hyy).sum(1)
            else:
                hxy = jnp.concatenate([s2 * xy, v2 * x2 * dy + v1 * dy, v2 * xy * dy + v1 * dx,
                                       t2 * xy * q1, t2 * xy * q2 + 2 * t1 * (x2 + y2) + 2 * t0], -1)
                Jm = J.reshape(D, D); Gm = (Jm @ Jm.T).reshape(n, 2, n, 2).transpose(0, 2, 1, 3)    # i,j,a,b
                gd = Gm[ii, ii]                                                 # n,2,2
                gp = gd[:, None] + gd[None] - Gm - Gm.transpose(0, 1, 3, 2)     # sym in a,b combined with ij->ji
                Bm = -jnp.stack([gx, gy], -1)
                Bm = Bm.at[ii, ii].add(jnp.stack([gx.sum(1), gy.sum(1)], -1))
                B2 = Bm.transpose(0, 2, 1, 3).reshape(n * C, D)
                JF = (B2 @ Jm).reshape(n, C, D)
                LF = (B2 @ LX.reshape(D)).reshape(n, C) + (hxx * gp[..., 0, 0, None] + hyy * gp[..., 1, 1, None] + hxy * (gp[..., 0, 1] + gp[..., 1, 0])[..., None]).sum(1)
            nS, a_ = c.As, ns_
            U = U + F[:, nS].sum(); gU = gU + JF[:, nS].sum(0); lU = lU + LF[:, nS].sum()
            tri = lambda lo, hi: (F[:, lo:hi], JF[:, lo:hi], LF[:, lo:hi])
            S_ = tri(0, nS); Vx = tri(a_, a_ + c.Av); Ex = tri(a_ + c.Av, a_ + nv); Vy = tri(a_ + nv, a_ + nv + c.Av); Ey = tri(a_ + nv + c.Av, a_ + 2 * nv)
            o = a_ + 2 * nv; T1 = tri(o, o + nt); T2 = tri(o + nt, o + 2 * nt)
            lin = lambda M, t: (t[0] @ M.T, jnp.einsum('mv,nvk->nmk', M, t[1]), t[2] @ M.T)
            mul = lambda u, v: (u[0] * v[0], u[0][..., None] * v[1] + v[0][..., None] * u[1], u[0] * v[2] + v[0] * u[2] + 2 * jnp.sum(u[1] * v[1], -1))
            add = lambda *t: tuple(sum(q) for q in zip(*t)); neg = lambda t: tuple(-q for q in t)
            P, Q = p[f'P{l}'], p[f'Q{l}']; qv = add(mul(lin(P, Vx), lin(Q, Vx)), mul(lin(P, Vy), lin(Q, Vy)))
            P, Q = p[f'Pt{l}'], p[f'Qt{l}']; qt = add(mul(lin(P, T1), lin(Q, T1)), mul(lin(P, T2), lin(Q, T2)))
            X1, X2, X3 = p[f'X1{l}'], p[f'X2{l}'], p[f'X3{l}']
            ax, ay, bx, by = lin(X1, Vx), lin(X1, Vy), lin(X2, Vx), lin(X2, Vy)
            qx = add(mul(lin(X3, T1), add(mul(ax, bx), neg(mul(ay, by)))), mul(lin(X3, T2), add(mul(ax, by), mul(ay, bx))))
            z = [S_, qv, qt, qx] + ([hprev] if l else [])
            z = tuple(jnp.concatenate(q, 1) for q in zip(*z)); z = lin(p[f'W{l}'], z)
            h = jnp.tanh(z[0] + p[f'b{l}']); h1 = 1 - h * h
            h = (h, h1[..., None] * z[1], h1 * z[2] - 2 * h * h1 * jnp.sum(z[1] ** 2, -1))
            w = p[f'uh{l}']; U = U + (h[0] @ w).sum(); gU = gU + w @ h[1].sum(0); lU = lU + (h[2] @ w).sum()
            g = lin(p[f'cv{l}'], h); t1_, t2_ = lin(p[f'ct{l}'], T1), lin(p[f'ct{l}'], T2)
            red = lambda t: tuple(q.sum(1) for q in t)
            xx = add(red(Ex), red(mul(add(g, t1_), Vx)), red(mul(t2_, Vy)))
            yy = add(red(Ey), red(mul(add(g, neg(t1_)), Vy)), red(mul(t2_, Vx)))
            xi = tuple(jnp.stack(q, 1) for q in zip(xx, yy))
            if l == 0:                                                        # plane waves act on bare coordinates
                G = s.G; ph = X @ G.T; Co = jnp.cos(ph); Si = jnp.sin(ph); rc = Co.sum(0); rs_ = Si.sum(0); g2 = jnp.sum(G * G, 1)
                pw = p['pw'][s.gi] / n; U = U + jnp.sum(pw * (rc ** 2 + rs_ ** 2))
                gU = gU + (2 * (Co * rs_ - Si * rc) * pw @ G).reshape(-1)
                lU = lU + jnp.sum(pw * g2 * (2 * n - 2 * (rc ** 2 + rs_ ** 2)))
                Gb = G * (p['pwb'][s.gi] / n)[:, None]
                v = (Si * rc - Co * rs_) @ Gb                                 # xi_i = sum_G Gb sin(G(x_i - x_j)) over j
                cc = Co[:, None] * Co[None] + Si[:, None] * Si[None]          # cos G(x_i-x_j) i,j,G
                M = jnp.einsum('ijg,ga,gb->iajb', -cc, Gb, G)
                M = M.at[ii, :, ii, :].add(jnp.einsum('ig,ga,gb->iab', Co * rc + Si * rs_, Gb, G))
                xi = (xi[0] + v, xi[1] + M.reshape(n, 2, D), xi[2] - 2 * (Si * rc - Co * rs_) @ (Gb * g2[:, None]))
                xi = cap3(xi); X = X + xi[0]; J = jnp.eye(D).reshape(n, 2, D) + xi[1]; LX = xi[2]
            else: xi = cap3(xi); X = X + xi[0]; J = J + xi[1]; LX = LX + xi[2]
            hprev = h
        Jm = J.reshape(D, D); Gm = (Jm @ Jm.T).reshape(n, 2, n, 2); la, sg = U, 1.; dy = jnp.zeros((n, 2)); lp = lU
        for lo, hi, k in ((0, c.nup, s.k[0]), (c.nup, n, s.k[1])):
            Y = X[lo:hi]; ph = Y @ k.T; C, S = jnp.cos(ph), jnp.sin(ph); m = hi - lo; one = jnp.ones((m, 1)); zz = jnp.zeros((m, 1))
            M = jnp.concatenate([one, C, S], 1); a, b = jnp.linalg.slogdet(M); A = jnp.linalg.inv(M); la = la + b; sg = sg * a
            d1 = [jnp.concatenate([zz, -S * k[:, a_], C * k[:, a_]], 1) @ A for a_ in (0, 1)]
            hh = lambda e, f: jnp.sum(jnp.concatenate([zz, -C * k[:, e] * k[:, f], -S * k[:, e] * k[:, f]], 1) * A.T, 1)
            g = Gm[lo:hi, :, lo:hi, :]; gi = jnp.arange(m)
            F1 = jnp.stack([jnp.diagonal(q) for q in d1], 1); dy = dy.at[lo:hi].set(F1)
            lp = lp + jnp.sum(F1 * LX[lo:hi]) + jnp.sum(hh(0, 0) * g[gi, 0, gi, 0] + hh(1, 1) * g[gi, 1, gi, 1] + 2 * hh(0, 1) * g[gi, 0, gi, 1])
            for e in (0, 1):
                for f in (0, 1): lp = lp - jnp.sum(d1[e] * d1[f].T * g[:, e, :, f])
        return la, gU + dy.reshape(D) @ Jm, lp

def ewald_fn(c):
    """Ewald energy per configuration, lengths in bohr; same formula as the verifier, cheaper splitting table"""
    import sys; sys.path.insert(0, '/home/claude/quantum-many-body-leaderboard/verifier')
    from qrec_verify.continuum import Ewald, make_cell
    return Ewald.build(make_cell(2, 'square', c.nup, c.n - c.nup, c.rs).A).energy_fn(c.n)

def eloc_fn(m):
    V = ewald_fn(m.c); rs2 = m.c.rs ** 2
    def f(p, x):
        la, g, l = m.lap(p, x)
        return -0.5 * (l + jnp.sum(g * g)) / rs2 + V(x), la
    return f
