"""Iterated backflow with three-electron features for the 2D electron gas, square cell, Gamma.
psi(): log|psi| and sign, plain JAX (what the verifier sees).
eloc(): the same state with a hand-written forward Laplacian (Gram-matrix form), for training.
Lengths inside are in units of rs."""

import os, sys
import numpy as np, jax, jax.numpy as jnp
from collections import namedtuple

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from state import LAW_B, LAW_S, OPEN, SECTOR, _occupied, _open, open_det, _shells, cell, law, lift_table, nearest

jax.config.update('jax_enable_x64', True)
Cfg = namedtuple('Cfg', 'n nup L rs K As Av At Mv Mt Mx H layers npw lattice')


def make_cfg(nup=29, ndn=29, rs=5.0, K=8, As=6, Av=6, At=4, Mv=8, Mt=4, Mx=4, H=12, layers=2, npw=4, lattice='square'):
    n = nup + ndn
    return Cfg(n, nup, float(cell(n, lattice)[0, 0]), rs, K, As, Av, At, Mv, Mt, Mx, H, layers, npw, lattice)


box = lambda c: cell(c.n, c.lattice)  # rows: the vectors of the cell, in rs


def shells(L, nshell):
    m = np.stack(np.meshgrid(np.arange(-9, 10), np.arange(-9, 10), indexing='ij'), -1).reshape(-1, 2)
    m2 = (m**2).sum(1)
    vals = sorted(set(m2.tolist()) - {0})[:nshell]
    out, idx = [], []
    for s, v in enumerate(vals):
        for g in m[m2 == v]:
            if g[0] > 0 or (g[0] == 0 and g[1] > 0):
                out.append(g)
                idx.append(s)
    return 2 * np.pi / L * np.array(out, float).reshape(-1, 2), np.array(idx, int)


def closed_shell(ns, L):
    m = np.stack(np.meshgrid(np.arange(-9, 10), np.arange(-9, 10), indexing='ij'), -1).reshape(-1, 2)
    m2 = (m**2).sum(1)
    o = np.argsort(m2, kind='stable')
    m, m2 = m[o][:ns], m2[o]
    assert m2[ns] > m2[ns - 1]
    k = np.array([g for g in m if g[0] > 0 or (g[0] == 0 and g[1] > 0)], float)
    assert 2 * len(k) + 1 == ns
    return 2 * np.pi / L * k


def init_params(c, seed=0, scale=0.02, pair='', lifts=0, spinwaves=False, law_=False):
    r = np.random.default_rng(seed)
    p = {}
    p['u'] = np.zeros((2, c.K))
    p['pw'] = np.zeros(c.npw)
    p['pwb'] = np.zeros(c.npw)
    for l in range(c.layers):
        nin = c.As + c.Mv + c.Mt + c.Mx + (c.H if l else 0)
        q = dict(
            ws=r.normal(size=(2, c.K, c.As)) * 0.3,
            wv=r.normal(size=(2, c.K, c.Av)) * 0.3,
            wt=r.normal(size=(2, c.K, c.At)) * 0.3,
            P=r.normal(size=(c.Mv, c.Av)) * 0.5,
            Q=r.normal(size=(c.Mv, c.Av)) * 0.5,
            Pt=r.normal(size=(c.Mt, c.At)) * 0.5,
            Qt=r.normal(size=(c.Mt, c.At)) * 0.5,
            X1=r.normal(size=(c.Mx, c.Av)) * 0.5,
            X2=r.normal(size=(c.Mx, c.Av)) * 0.5,
            X3=r.normal(size=(c.Mx, c.At)) * 0.5,
            W=r.normal(size=(c.H, nin)) * 0.5 / np.sqrt(nin),
            b=r.normal(size=c.H) * 0.5,
            uh=r.normal(size=c.H) * 0.02,
            eta=np.zeros((2, c.K)),
            cv=r.normal(size=(c.Av, c.H)) * 0.005,
            ct=np.zeros((c.Av, c.At)),
        )
        if l:
            q['u'] = np.zeros((2, c.K))
        for k, v in q.items():
            p[f'{k}{l}'] = v
    for k in pair.split(',') if pair else []:
        p[k] = np.zeros(c.K)
    if lifts:
        p['cl'] = np.zeros(lifts)
    if law_:
        p['cq'] = np.zeros((len(LAW_B), len(LAW_S)))
    if spinwaves and 0 < c.nup < c.n:
        p['sw'], p['swb'] = np.zeros(c.npw), np.zeros(c.npw)
    return p


cuspF = lambda rs: (float(2.4 / np.sqrt(rs)), float(1.5 / np.sqrt(rs)))  # like, unlike, in rs


def radial(r, Lc, K):
    """even Gaussians with a smooth cutoff at half the cell: value, f'/r, f'' ; shapes r.shape+(K,)"""
    h = 0.7
    w = 0.6
    ck = jnp.arange(K, dtype=r.dtype) * h
    r = r[..., None]
    a = jnp.exp(-((r - ck) ** 2) / (2 * w * w))
    b = jnp.exp(-((r + ck) ** 2) / (2 * w * w))
    g = a + b
    g1 = (-(r - ck) * a - (r + ck) * b) / w**2
    g2 = (((r - ck) ** 2 / w**2 - 1) * a + ((r + ck) ** 2 / w**2 - 1) * b) / w**2
    s = jnp.maximum(1 - r * r / Lc**2, 0.0)
    c0 = s**3
    c1 = -6 * r / Lc**2 * s**2
    c2 = -6 / Lc**2 * s**2 + 24 * r * r / Lc**4 * s
    return g * c0, (g1 * c0 + g * c1) / r, g2 * c0 + 2 * g1 * c1 + g * c2


def radial0(r2, Lc, K):
    h = 0.7
    w = 0.6
    r = jnp.sqrt(r2)[..., None]
    ck = jnp.arange(K, dtype=r.dtype) * h
    s = jnp.maximum(1 - r * r / Lc**2, 0.0)
    return (jnp.exp(-((r - ck) ** 2) / (2 * w * w)) + jnp.exp(-((r + ck) ** 2) / (2 * w * w))) * s**3


def cuspf(r, F, gam, Lc):
    e = -gam * F * jnp.exp(-r / F)
    e1 = -e / F
    e2 = e / F**2
    s = jnp.maximum(1 - r * r / Lc**2, 0.0)
    c0 = s**3
    c1 = -6 * r / Lc**2 * s**2
    c2 = -6 / Lc**2 * s**2 + 24 * r * r / Lc**4 * s
    return e * c0, (e1 * c0 + e * c1) / r, e2 * c0 + 2 * e1 * c1 + e * c2


XCAP = 0.9  # no electron is moved further than this (in rs) by one stage; ordinary moves are 0.1 to 0.6


def cap(xi):
    s_ = jnp.sum(xi * xi, -1, keepdims=True) / XCAP**2
    return xi * (1 + s_ * s_) ** -0.25


def cap3(xi):
    """cap() on a (value, jacobian, laplacian) triple of shapes (n,2) (n,2,D) (n,2)"""
    v, J, L_ = xi
    c2 = XCAP**2
    t = jnp.sum(v * v, 1) / c2
    dt = 2 * jnp.einsum('na,nak->nk', v, J) / c2
    lt = 2 * (jnp.sum(v * L_, 1) + jnp.sum(J * J, (1, 2))) / c2
    q = 1 + t * t
    f = q**-0.25
    f1 = -0.5 * t * q**-1.25
    f2 = -0.5 * q**-1.25 + 1.25 * t * t * q**-2.25
    df = f1[:, None] * dt
    lf = f1 * lt + f2 * jnp.sum(dt * dt, 1)
    return v * f[:, None], J * f[:, None, None] + v[..., None] * df[:, None], L_ * f[:, None] + v * lf[:, None] + 2 * jnp.einsum('nak,nk->na', J, df)


class Model:
    def __init__(s, c, dt=jnp.float64):
        s.c = c
        s.dt = dt
        s.F = cuspF(c.rs)
        n = c.n
        s.Lc = c.L / 2
        sp = np.array([0] * c.nup + [1] * (n - c.nup))
        s.same = jnp.asarray(sp[:, None] == sp[None])
        s.off = jnp.asarray(~np.eye(n, dtype=bool))
        s.sz = jnp.asarray(1 - 2 * sp[:, None], dt)
        s.k = [jnp.asarray(_occupied(m, box(c), c.lattice), dt) for m in (c.nup, n - c.nup) if m]  # one determinant if all spins are alike
        s.ko = _open(c.nup, box(c), c.lattice) if c.nup == n else None
        G, gi = _shells(box(c), c.npw, c.lattice)
        s.G = jnp.asarray(G, dt)
        s.gi = jnp.asarray(gi)
        # indices of ordered pairs i != j grouped by spin relation, used as masks through weights
        s.ms = (s.same & s.off).astype(dt)
        s.mo = (~s.same).astype(dt)

    # ---------- plain value ----------
    def logpsi(s, p, x):
        c = s.c
        n = c.n
        x = x.reshape(n, 2) / c.rs
        X = x
        U = 0.0
        hprev = None
        for l in range(c.layers):
            d = X[:, None] - X[None]
            d = d + jax.lax.stop_gradient(nearest(d, box(c), jnp) - d)
            r2 = jnp.sum(d * d, -1)
            r2 = jnp.where(s.off, r2, 1.0)
            B = radial0(r2, s.Lc, c.K)  # n,n,K
            Bs = B * s.ms[..., None]
            Bo = B * s.mo[..., None]
            if l == 0:
                r = jnp.sqrt(r2)
                cu = jnp.maximum(1 - r2 / s.Lc**2, 0.0) ** 3
                U = U - 0.5 * jnp.sum(cu * (s.ms * c.rs / 3 * s.F[0] * jnp.exp(-r / s.F[0]) + s.mo * c.rs * s.F[1] * jnp.exp(-r / s.F[1])))
                ph = X @ s.G.T
                C = jnp.cos(ph)
                S = jnp.sin(ph)
                rc = C.sum(0)
                rs_ = S.sum(0)
                U = U + jnp.sum(p['pw'][s.gi] * (rc**2 + rs_**2)) / n
                xi = (S * rc - C * rs_) @ (s.G * (p['pwb'][s.gi] / n)[:, None])
                if 'sw' in p:  # the same for the spin density
                    rc, rs_ = (C * s.sz).sum(0), (S * s.sz).sum(0)
                    U = U + jnp.sum(p['sw'][s.gi] * (rc**2 + rs_**2)) / n
                    xi = xi + s.sz * ((S * rc - C * rs_) @ (s.G * (p['swb'][s.gi] / n)[:, None]))
            else:
                xi = 0.0
            U = U + 0.5 * jnp.sum(Bs.sum((0, 1)) * p['u' if l == 0 else f'u{l}'][0] + Bo.sum((0, 1)) * p['u' if l == 0 else f'u{l}'][1])
            t1 = d[..., 0] ** 2 - d[..., 1] ** 2
            t2 = 2 * d[..., 0] * d[..., 1]

            def contr(T):
                return jnp.einsum('ijk,ij->ik', Bs, T), jnp.einsum('ijk,ij->ik', Bo, T)

            s0 = Bs.sum(1), Bo.sum(1)
            vx = contr(d[..., 0])
            vy = contr(d[..., 1])
            ta = contr(t1)
            tb = contr(t2)
            app = lambda q, w: q[0] @ w[0] + q[1] @ w[1]
            ss = app(s0, p[f'ws{l}'])
            V = jnp.stack([app(vx, p[f'wv{l}']), app(vy, p[f'wv{l}'])], -1)  # n,Av,2
            T = jnp.stack([app(ta, p[f'wt{l}']), app(tb, p[f'wt{l}'])], -1)
            qv = jnp.sum((p[f'P{l}'] @ V) * (p[f'Q{l}'] @ V), -1)
            qt = jnp.sum((p[f'Pt{l}'] @ T) * (p[f'Qt{l}'] @ T), -1)
            a = p[f'X1{l}'] @ V
            b = p[f'X2{l}'] @ V
            t = p[f'X3{l}'] @ T
            qx = t[..., 0] * (a[..., 0] * b[..., 0] - a[..., 1] * b[..., 1]) + t[..., 1] * (a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0])
            z = [ss, qv, qt, qx] + ([hprev] if l else [])
            h = jnp.tanh(jnp.concatenate(z, -1) @ p[f'W{l}'].T + p[f'b{l}'])
            U = U + jnp.sum(h @ p[f'uh{l}'])
            xi = xi + jnp.stack([app(vx, p[f'eta{l}'][..., None])[:, 0], app(vy, p[f'eta{l}'][..., None])[:, 0]], -1)
            g = h @ p[f'cv{l}'].T  # n,Av
            tt = jnp.einsum('at,nta->nat' if False else 'vt,ntb->nvb', p[f'ct{l}'], T)  # n,Av,2 : tensor per vector channel
            xi = xi + jnp.einsum('nv,nvb->nb', g, V)
            xi = xi + jnp.stack([jnp.sum(tt[..., 0] * V[..., 0] + tt[..., 1] * V[..., 1], 1), jnp.sum(tt[..., 1] * V[..., 0] - tt[..., 0] * V[..., 1], 1)], -1)
            X = X + cap(xi)
            hprev = h
        sg, la = 1.0, U
        for Y, k in zip((X[: c.nup], X[c.nup :]), s.k):
            ph = Y @ k.T
            M = jnp.concatenate([jnp.ones((Y.shape[0], 1), s.dt), jnp.cos(ph), jnp.sin(ph)], 1)
            a, b = jnp.linalg.slogdet(M) if s.ko is None else open_det(M, Y @ s.ko.T, SECTOR)
            sg = sg * a
            la = la + b
        if 'f0' in p:
            O = s.extra(p, x, X)
            if 'cl' in p:
                O = O + s.lifts(p, X)
            if 'cq' in p:
                O = O + law(p['cq'], X, c.nup, s.k)
            sg = sg * jnp.sign(1 + O)
            la = la + jnp.log(jnp.abs(1 + O))
        return sg, la

    def table(s, count):
        if getattr(s, 'tab', None) is None or s.tab['n'] != count:
            t = lift_table(s.c.nup, s.c.n - s.c.nup, count)
            g = 2 * np.pi / s.c.L
            s.tab = {**t, **{k: t[k].astype(np.int32) for k in 'akblc'}, 'n': count, 'K': tuple(v * g for v in t['K'])}
        return s.tab

    def lifted(s, p, Y):
        """pieces shared by the value and the derivatives of the lifts: waves, their expansion in the occupied ones"""
        t = s.table(p['cl'].size)
        u = s.c.nup
        out = []
        for y, k, K in ((Y[:u], s.k[0], t['K'][0]), (Y[u:], s.k[1], t['K'][1])):
            ph = y @ k.T
            C, S = jnp.cos(ph), jnp.sin(ph)
            m = jnp.concatenate([jnp.ones((y.shape[0], 1), y.dtype), C, S], 1)
            iv = jnp.linalg.inv(m)
            h = k.shape[0]
            c_, s_ = iv[1 : 1 + h] / 2, iv[1 + h :] / 2
            E = jax.lax.complex(
                jnp.concatenate([iv[:1], c_, c_]), jnp.concatenate([0 * iv[:1], -s_, s_])
            )  # inverse of the matrix of exp(i k y): wave, electron
            K = jnp.asarray(K, y.dtype)
            pk = K @ y.T
            f = jax.lax.complex(jnp.cos(pk), jnp.sin(pk))
            out.append((f, E, f @ E.T, C, S, iv, K))
        return t, 2 * p['cl'][t['c']], out

    def lifts(s, p, Y):
        t, T, (a, b) = s.lifted(p, Y)
        return jnp.sum(T * jnp.real(a[2][t['a'], t['k']] * b[2][t['b'], t['l']]))

    def lifts_lap(s, p, Y, G):
        """lifts() with its gradient over the moved coordinates and its second derivatives contracted with G"""
        t, T, q = s.lifted(p, Y)
        u = s.c.nup
        n = s.c.n
        idx = ((t['a'], t['k']), (t['b'], t['l']))
        P = [q[0][2][idx[0]], q[1][2][idx[1]]]
        O = jnp.sum(T * jnp.real(P[0] * P[1]))
        gr = []
        sec = 0.0
        B = []
        for z, (lo, hi, k) in enumerate(((0, u, s.k[0]), (u, n, s.k[1]))):
            f, E, _, C, S, iv, K = q[z]
            m = hi - lo
            ii = jnp.arange(m)
            zz = jnp.zeros((m, 1))
            row = lambda a, b: jnp.concatenate([zz, a, b], 1) @ iv
            W = jnp.stack([row(-S * k[:, a], C * k[:, a]) for a in (0, 1)])
            R = jnp.stack([1j * K[:, a, None] * f - f @ W[a].T for a in (0, 1)])  # a, K, i
            V = jnp.zeros((f.shape[0], m), f.dtype).at[idx[z]].add(T * P[1 - z]) @ E
            S1 = jnp.real(jnp.einsum('aKi,Kj->aij', R, V))
            gr.append(jnp.stack([S1[a][ii, ii] for a in (0, 1)], 1))
            g = G[lo:hi, :, lo:hi, :]
            sec = sec - 2 * jnp.einsum('iajb,aij,bji->', g, S1, W)
            for a, b, w in ((0, 0, 1.0), (1, 1, 1.0), (0, 1, 2.0)):
                R2 = -K[:, a, None] * K[:, b, None] * f - f @ row(-C * k[:, a] * k[:, b], -S * k[:, a] * k[:, b]).T
                sec = sec + w * jnp.sum(g[ii, a, ii, b] * jnp.sum(jnp.real(R2 * V), 0))
            B.append(jnp.stack([R[a][idx[z][0]] * E[idx[z][1]] for a in (0, 1)], 2).reshape(len(t['c']), 2 * m))  # lift, electron and direction
        M = G[:u, :, u:, :].reshape(2 * u, 2 * (n - u))
        re, im = jnp.real, jnp.imag
        X = B[1] * T[:, None]
        sec = sec + 2 * jnp.sum(M * (re(B[0]).T @ re(X) - im(B[0]).T @ im(X)))
        return O, jnp.concatenate(gr), sec

    def extra(s, p, x, Y):
        """second order in the motion of a pair with opposite spins: sum of radial functions of the bare distance times second derivatives of the
        two determinants, over their product. f0, f2: one derivative on each electron, flat and along the line between them; e0, e2: both on one electron"""
        c = s.c
        u = c.nup
        d = x[:u, None] - x[None, u:]
        d = d + jax.lax.stop_gradient(nearest(d, box(c), jnp) - d)
        r2 = jnp.sum(d * d, -1)
        B = radial0(r2, s.Lc, c.K)
        h = -jnp.expm1(-r2 / 0.25) / r2
        F = []
        H = []
        M = []
        A = []
        for y, k in ((Y[:u], s.k[0]), (Y[u:], s.k[1])):
            ph = y @ k.T
            C, S = jnp.cos(ph), jnp.sin(ph)
            z = jnp.zeros((y.shape[0], 1))
            q = jnp.concatenate([z + 1, C, S], 1)
            iv = jnp.linalg.inv(q)
            kx, ky = k[:, 0], k[:, 1]
            dg = lambda a, b: jnp.sum(jnp.concatenate([z, a, b], 1) * iv.T, 1)
            F.append((dg(-S * kx, C * kx), dg(-S * ky, C * ky)))
            H.append((dg(-C * kx * kx, -S * kx * kx), dg(-C * kx * ky, -S * kx * ky), dg(-C * ky * ky, -S * ky * ky)))
            M.append(q)
            A.append(iv)
        flat = F[0][0][:, None] * F[1][0] + F[0][1][:, None] * F[1][1]
        line = (d[..., 0] * F[0][0][:, None] + d[..., 1] * F[0][1][:, None]) * (d[..., 0] * F[1][0] + d[..., 1] * F[1][1]) * h - 0.5 * h * r2 * flat
        O = jnp.sum((B @ p['f0']) * flat + (B @ p['f2']) * line)
        if 'e0' in p:
            dd = d[..., 0] ** 2, 2 * d[..., 0] * d[..., 1], d[..., 1] ** 2
            tr = [q[0] + q[2] for q in H]
            t = tr[0][:, None] + tr[1]
            al = sum(a * (p_[:, None] + q_) for a, p_, q_ in zip(dd, H[0], H[1])) * h - 0.5 * h * r2 * t
            O = O + jnp.sum((B @ p['e0']) * t + (B @ p['e2']) * al)
        return O

    def extra_lap(s, p, x, Y, J, LY, G):
        """extra() with its gradient and Laplacian over x, from the coordinate map's Jacobian J (n,2,D), Laplacian LY and Gram matrix G = J J^T (n,2,n,2)"""
        c = s.c
        u = c.nup
        n = c.n
        D = 2 * n
        one = 'e0' in p
        i2 = jnp.eye(2)
        d = x[:u, None] - x[None, u:]
        d = nearest(d, box(c), jnp)
        r2 = jnp.sum(d * d, -1)
        r = jnp.sqrt(r2)

        # T_ab = a(r) delta_ab + b(r) d_a d_b as radial functions of r, with a'/r, a'' and so on
        def radial_pair(w0, w2):
            def f(r):
                B = radial0(r * r, s.Lc, c.K)
                e = -jnp.expm1(-r * r / 0.25)
                v = B @ w2
                return jnp.stack([B @ w0 - 0.5 * e * v, e / (r * r) * v])

            o = jnp.ones_like(r)
            f1 = lambda r: jax.jvp(f, (r,), (o,))[1]
            v0 = f(r)
            v1, v2 = jax.jvp(f1, (r,), (o,))
            return v0, v1 / r, v2

        dd = jnp.einsum('ija,ijb->ijab', d, d)

        def tensor(w0, w2):
            v, v1, v2 = radial_pair(w0, w2)
            m = lambda q: q[..., None, None]
            T = m(v[0]) * i2 + m(v[1]) * dd
            dT = (
                jnp.einsum('ij,ab,ijc->ijabc', v1[0], i2, d)
                + jnp.einsum('ij,ijab,ijc->ijabc', v1[1], dd, d)
                + jnp.einsum('ij,ac,ijb->ijabc', v[1], i2, d)
                + jnp.einsum('ij,bc,ija->ijabc', v[1], i2, d)
            )
            return T, dT, m(v2[0] + v1[0] + 2 * v[1]) * i2 + m(v2[1] + 5 * v1[1]) * dd

        F, dF, lF, H, dH, lH = [], [], [], [], [], []
        for lo, hi, k in ((0, u, s.k[0]), (u, n, s.k[1])):
            y = Y[lo:hi]
            m = hi - lo
            ph = y @ k.T
            C, S = jnp.cos(ph), jnp.sin(ph)
            z = jnp.zeros((m, 1))
            inv = jnp.linalg.inv(jnp.concatenate([z + 1, C, S], 1))
            ii = jnp.arange(m)
            pw = [
                jnp.stack([jnp.prod(jnp.stack([k[:, a] for a in t]), 0) for t in ts])
                for ts in (
                    ((0,), (1,)),
                    ((0, 0), (0, 1), (1, 1)),
                    ((0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)),
                    ((0, 0, 0, 0), (0, 0, 0, 1), (0, 0, 1, 1), (0, 1, 1, 1), (1, 1, 1, 1)),
                )
            ]
            row = lambda a, b: jnp.concatenate([jnp.broadcast_to(z, (a.shape[0], m, 1)), a, b], 2) @ inv  # derivative index, i, j
            W = row(-S * pw[0][:, None], C * pw[0][:, None])
            X2 = row(-C * pw[1][:, None], -S * pw[1][:, None])
            X3 = row(S * pw[2][:, None], -C * pw[2][:, None])
            X4 = row(C * pw[3][:, None], S * pw[3][:, None]) if one else None
            g = G[lo:hi, :, lo:hi, :]
            gd = g[ii, :, ii, :]
            Jm = J[lo:hi]
            Lm = LY[lo:hi]
            at = lambda X, k_: X[k_]  # number of y among the derivatives labels them
            Z = jnp.einsum('jblc,bjl->cjl', g, W)
            H2 = jnp.stack([jnp.stack([X2[0], X2[1]]), jnp.stack([X2[1], X2[2]])])  # b,c,j,i
            Hg = jnp.einsum('jbc,bcji->ji', g[ii, :, ii, :], H2)

            def both(X, Xc, Xcc):
                """X[i,j]: rows replaced by a derivative; Xc, Xcc: one and two derivatives more.  Diagonal elements: value, gradient, Laplacian"""
                gr = jnp.einsum('cii,ick->ik', Xc, Jm) - jnp.einsum('il,cli,lck->ik', X, W, Jm)
                l = jnp.einsum('cii,ic->i', Xc, Lm) - jnp.einsum('il,cli,lc->i', X, W, Lm)
                l = (
                    l
                    + jnp.einsum('ibc,bcii->i', gd, Xcc)
                    - 2 * jnp.einsum('jbic,cij,bji->i', g, Xc, W)
                    - jnp.einsum('ij,ji->i', X, Hg)
                    + 2 * jnp.einsum('ij,cjl,cli->i', X, Z, W)
                )
                return X[ii, ii], gr, l

            q = [both(W[a], jnp.stack([X2[a], X2[a + 1]]), jnp.stack([jnp.stack([X3[a], X3[a + 1]]), jnp.stack([X3[a + 1], X3[a + 2]])])) for a in (0, 1)]
            F.append(jnp.stack([v[0] for v in q], 1))
            dF.append(jnp.stack([v[1] for v in q], 1))
            lF.append(jnp.stack([v[2] for v in q], 1))
            if one:
                q = [
                    both(X2[a], jnp.stack([X3[a], X3[a + 1]]), jnp.stack([jnp.stack([X4[a], X4[a + 1]]), jnp.stack([X4[a + 1], X4[a + 2]])])) for a in (0, 1, 2)
                ]
                sym = lambda e: jnp.stack([jnp.stack([q[0][e], q[1][e]], 1), jnp.stack([q[1][e], q[2][e]], 1)], 1)
                H.append(sym(0))
                dH.append(sym(1))
                lH.append(sym(2))
        ju, jd = jnp.arange(u), jnp.arange(u, n)
        T, dT, lT = tensor(p['f0'], p['f2'])
        a, b = jnp.einsum('ijab,jb->ia', T, F[1]), jnp.einsum('ijab,ia->jb', T, F[0])
        O = jnp.sum(a * F[0])
        gx = jnp.einsum('ijabc,ia,jb->ijc', dT, F[0], F[1])
        gO = jnp.zeros((n, 2)).at[ju].add(gx.sum(1)).at[jd].add(-gx.sum(0)).reshape(D) + jnp.einsum('ia,iak->k', a, dF[0]) + jnp.einsum('jb,jbk->k', b, dF[1])
        lO = (
            2 * jnp.einsum('ijab,ia,jb->', lT, F[0], F[1])
            + jnp.sum(a * lF[0])
            + jnp.sum(b * lF[1])
            + 2 * jnp.einsum('ijab,iajb->', T, jnp.tensordot(dF[0], dF[1], ((2,), (2,))))
        )
        # derivative of T on electrons i (+) and j (-), of the determinants on every electron
        V0, V1 = dF[0].reshape(u, 2, n, 2), dF[1].reshape(n - u, 2, n, 2)
        t0 = jnp.einsum('ijabc,jb->ijac', dT, F[1])
        t1 = jnp.einsum('ijabc,ia->ijbc', dT, F[0])
        lO = lO + 2 * (
            jnp.einsum('ijac,iaic->', t0, V0[:, :, ju])
            - jnp.einsum('ijac,iajc->', t0, V0[:, :, jd])
            + jnp.einsum('ijbc,jbic->', t1, V1[:, :, ju])
            - jnp.einsum('ijbc,jbjc->', t1, V1[:, :, jd])
        )
        if one:
            T, dT, lT = tensor(p['e0'], p['e2'])
            O = O + jnp.einsum('ijab,iab->', T, H[0]) + jnp.einsum('ijab,jab->', T, H[1])
            h = H[0][:, None] + H[1]
            gx = jnp.einsum('ijabc,ijab->ijc', dT, h)
            a, b = T.sum(1), T.sum(0)
            gO = (
                gO
                + jnp.zeros((n, 2)).at[ju].add(gx.sum(1)).at[jd].add(-gx.sum(0)).reshape(D)
                + jnp.einsum('iab,iabk->k', a, dH[0])
                + jnp.einsum('jab,jabk->k', b, dH[1])
            )
            lO = lO + 2 * jnp.einsum('ijab,ijab->', lT, h) + jnp.sum(a * lH[0]) + jnp.sum(b * lH[1])
            V0, V1 = dH[0].reshape(u, 2, 2, n, 2), dH[1].reshape(n - u, 2, 2, n, 2)
            lO = lO + 2 * (
                jnp.einsum('ijabc,iabic->', dT, V0[:, :, :, ju])
                - jnp.einsum('ijabc,iabjc->', dT, V0[:, :, :, jd])
                + jnp.einsum('ijabc,jabic->', dT, V1[:, :, :, ju])
                - jnp.einsum('ijabc,jabjc->', dT, V1[:, :, :, jd])
            )
        return O, gO, lO

    # ---------- value, gradient and Laplacian ----------
    def lap(s, p, x):
        if s.ko is not None:  # small cells only: plain second derivatives
            f = lambda y: s.logpsi(p, y * s.c.rs)[1]
            y = x / s.c.rs
            return f(y), jax.grad(f)(y), jnp.trace(jax.hessian(f)(y))
        assert 'cq' not in p, 'the law of all lifts has no Laplacian here: use the compiled engine'
        """returns log|psi|, grad (2n,) and laplacian of log|psi| in units of 1/rs"""
        c = s.c
        n = c.n
        D = 2 * n
        x = x.reshape(n, 2) / c.rs
        X = x
        J = None
        LX = jnp.zeros((n, 2))
        U = 0.0
        gU = jnp.zeros(D)
        lU = 0.0
        hprev = None
        ii = jnp.arange(n)
        for l in range(c.layers):
            d = X[:, None] - X[None]
            d = nearest(d, box(c), jnp)
            r2 = jnp.where(s.off, jnp.sum(d * d, -1), 1.0)
            r = jnp.sqrt(r2)
            f0, f1, f2 = radial(r, s.Lc, c.K)  # f, f'/r, f''
            ff2 = (f2 - f1) / r2[..., None]  # Hess f = f1 I + ff2 d d
            sel = lambda f, w: jnp.where(s.same[..., None], f @ w[0], f @ w[1]) * s.off[..., None]
            # scalar channels: As + 1 (pair jastrow, weight 1/2) ; vector channels Av + 1 (eta)
            wu = p['u' if l == 0 else f'u{l}'] * 0.5
            Ws = jnp.concatenate([p[f'ws{l}'], wu[..., None]], -1)
            Wv = jnp.concatenate([p[f'wv{l}'], p[f'eta{l}'][..., None]], -1)
            Wt = p[f'wt{l}']
            ns_, nv, nt = c.As + 1, c.Av + 1, c.At
            Wall = jnp.concatenate([Ws, Wv, Wt], -1)
            a0 = sel(f0, Wall)
            a1 = sel(f1, Wall)
            a2 = sel(ff2, Wall)
            if l == 0:
                q = [jnp.where(s.same, u, v) * s.off * 0.5 for u, v in zip(cuspf(r, s.F[0], c.rs / 3, s.Lc), cuspf(r, s.F[1], c.rs, s.Lc))]
                k = c.As
                a0 = a0.at[..., k].add(q[0])
                a1 = a1.at[..., k].add(q[1])
                a2 = a2.at[..., k].add((q[2] - q[1]) / r2)
            dx, dy = d[..., 0:1], d[..., 1:2]

            def split(a):
                return a[..., :ns_], a[..., ns_ : ns_ + nv], a[..., ns_ + nv :]

            s0, v0, t0 = split(a0)
            s1, v1, t1 = split(a1)
            s2, v2, t2 = split(a2)
            x2, y2, xy = dx * dx, dy * dy, dx * dy
            # value, gx, gy, hxx, hyy, hxy(sym) for each channel component
            q1, q2 = x2 - y2, 2 * xy
            val = jnp.concatenate([s0, v0 * dx, v0 * dy, t0 * q1, t0 * q2], -1)
            gx = jnp.concatenate([s1 * dx, v1 * x2 + v0, v1 * xy, t1 * dx * q1 + 2 * t0 * dx, t1 * dx * q2 + 2 * t0 * dy], -1)
            gy = jnp.concatenate([s1 * dy, v1 * xy, v1 * y2 + v0, t1 * dy * q1 - 2 * t0 * dy, t1 * dy * q2 + 2 * t0 * dx], -1)
            hxx = jnp.concatenate(
                [
                    s1 + s2 * x2,
                    v2 * x2 * dx + 3 * v1 * dx,
                    v2 * x2 * dy + v1 * dy,
                    (t1 + t2 * x2) * q1 + 4 * t1 * x2 + 2 * t0,
                    (t1 + t2 * x2) * q2 + 4 * t1 * xy,
                ],
                -1,
            )
            hyy = jnp.concatenate(
                [
                    s1 + s2 * y2,
                    v2 * y2 * dx + v1 * dx,
                    v2 * y2 * dy + 3 * v1 * dy,
                    (t1 + t2 * y2) * q1 - 4 * t1 * y2 - 2 * t0,
                    (t1 + t2 * y2) * q2 + 4 * t1 * xy,
                ],
                -1,
            )
            F = val.sum(1)
            C = F.shape[-1]  # n, C
            if l == 0:
                # J = identity: gradients sit in place, Gram terms collapse to 2 * laplacian
                Bm = -jnp.stack([gx, gy], -1)  # i, j, C, 2
                Bm = Bm.at[ii, ii].add(jnp.stack([gx.sum(1), gy.sum(1)], -1))
                JF = Bm.transpose(0, 2, 1, 3).reshape(n, C, D)
                LF = 2 * (hxx + hyy).sum(1)
            else:
                hxy = jnp.concatenate([s2 * xy, v2 * x2 * dy + v1 * dy, v2 * xy * dy + v1 * dx, t2 * xy * q1, t2 * xy * q2 + 2 * t1 * (x2 + y2) + 2 * t0], -1)
                Jm = J.reshape(D, D)
                Gm = (Jm @ Jm.T).reshape(n, 2, n, 2).transpose(0, 2, 1, 3)  # i,j,a,b
                gd = Gm[ii, ii]  # n,2,2
                gp = gd[:, None] + gd[None] - Gm - Gm.transpose(0, 1, 3, 2)  # sym in a,b combined with ij->ji
                Bm = -jnp.stack([gx, gy], -1)
                Bm = Bm.at[ii, ii].add(jnp.stack([gx.sum(1), gy.sum(1)], -1))
                B2 = Bm.transpose(0, 2, 1, 3).reshape(n * C, D)
                JF = (B2 @ Jm).reshape(n, C, D)
                LF = (B2 @ LX.reshape(D)).reshape(n, C) + (
                    hxx * gp[..., 0, 0, None] + hyy * gp[..., 1, 1, None] + hxy * (gp[..., 0, 1] + gp[..., 1, 0])[..., None]
                ).sum(1)
            nS, a_ = c.As, ns_
            U = U + F[:, nS].sum()
            gU = gU + JF[:, nS].sum(0)
            lU = lU + LF[:, nS].sum()
            tri = lambda lo, hi: (F[:, lo:hi], JF[:, lo:hi], LF[:, lo:hi])
            S_ = tri(0, nS)
            Vx = tri(a_, a_ + c.Av)
            Ex = tri(a_ + c.Av, a_ + nv)
            Vy = tri(a_ + nv, a_ + nv + c.Av)
            Ey = tri(a_ + nv + c.Av, a_ + 2 * nv)
            o = a_ + 2 * nv
            T1 = tri(o, o + nt)
            T2 = tri(o + nt, o + 2 * nt)
            lin = lambda M, t: (t[0] @ M.T, jnp.einsum('mv,nvk->nmk', M, t[1]), t[2] @ M.T)
            mul = lambda u, v: (u[0] * v[0], u[0][..., None] * v[1] + v[0][..., None] * u[1], u[0] * v[2] + v[0] * u[2] + 2 * jnp.sum(u[1] * v[1], -1))
            add = lambda *t: tuple(sum(q) for q in zip(*t))
            neg = lambda t: tuple(-q for q in t)
            P, Q = p[f'P{l}'], p[f'Q{l}']
            qv = add(mul(lin(P, Vx), lin(Q, Vx)), mul(lin(P, Vy), lin(Q, Vy)))
            P, Q = p[f'Pt{l}'], p[f'Qt{l}']
            qt = add(mul(lin(P, T1), lin(Q, T1)), mul(lin(P, T2), lin(Q, T2)))
            X1, X2, X3 = p[f'X1{l}'], p[f'X2{l}'], p[f'X3{l}']
            ax, ay, bx, by = lin(X1, Vx), lin(X1, Vy), lin(X2, Vx), lin(X2, Vy)
            qx = add(mul(lin(X3, T1), add(mul(ax, bx), neg(mul(ay, by)))), mul(lin(X3, T2), add(mul(ax, by), mul(ay, bx))))
            z = [S_, qv, qt, qx] + ([hprev] if l else [])
            z = tuple(jnp.concatenate(q, 1) for q in zip(*z))
            z = lin(p[f'W{l}'], z)
            h = jnp.tanh(z[0] + p[f'b{l}'])
            h1 = 1 - h * h
            h = (h, h1[..., None] * z[1], h1 * z[2] - 2 * h * h1 * jnp.sum(z[1] ** 2, -1))
            w = p[f'uh{l}']
            U = U + (h[0] @ w).sum()
            gU = gU + w @ h[1].sum(0)
            lU = lU + (h[2] @ w).sum()
            g = lin(p[f'cv{l}'], h)
            t1_, t2_ = lin(p[f'ct{l}'], T1), lin(p[f'ct{l}'], T2)
            red = lambda t: tuple(q.sum(1) for q in t)
            xx = add(red(Ex), red(mul(add(g, t1_), Vx)), red(mul(t2_, Vy)))
            yy = add(red(Ey), red(mul(add(g, neg(t1_)), Vy)), red(mul(t2_, Vx)))
            xi = tuple(jnp.stack(q, 1) for q in zip(xx, yy))
            if l == 0:  # plane waves act on bare coordinates
                G = s.G
                ph = X @ G.T
                Co = jnp.cos(ph)
                Si = jnp.sin(ph)
                rc = Co.sum(0)
                rs_ = Si.sum(0)
                g2 = jnp.sum(G * G, 1)
                cc = Co[:, None] * Co[None] + Si[:, None] * Si[None]  # cos G(x_i-x_j) i,j,G
                for w, wb, z in (('pw', 'pwb', jnp.ones((n, 1))), ('sw', 'swb', s.sz)):  # waves of the density and of the spin density
                    if w not in p:
                        continue
                    rc, rs_ = (Co * z).sum(0), (Si * z).sum(0)
                    pw = p[w][s.gi] / n
                    U = U + jnp.sum(pw * (rc**2 + rs_**2))
                    gU = gU + (2 * z * (Co * rs_ - Si * rc) * pw @ G).reshape(-1)
                    lU = lU + jnp.sum(pw * g2 * (2 * n - 2 * (rc**2 + rs_**2)))
                    Gb = G * (p[wb][s.gi] / n)[:, None]
                    v = z * ((Si * rc - Co * rs_) @ Gb)  # xi_i = sum_G Gb sin(G(x_i - x_j)) over j
                    M = jnp.einsum('ijg,ga,gb->iajb', -cc * (z * z.T)[..., None], Gb, G)
                    M = M.at[ii, :, ii, :].add(jnp.einsum('ig,ga,gb->iab', z * (Co * rc + Si * rs_), Gb, G))
                    xi = (xi[0] + v, xi[1] + M.reshape(n, 2, D), xi[2] - 2 * z * ((Si * rc - Co * rs_) @ (Gb * g2[:, None])))
                xi = cap3(xi)
                X = X + xi[0]
                J = jnp.eye(D).reshape(n, 2, D) + xi[1]
                LX = xi[2]
            else:
                xi = cap3(xi)
                X = X + xi[0]
                J = J + xi[1]
                LX = LX + xi[2]
            hprev = h
        Jm = J.reshape(D, D)
        Gm = (Jm @ Jm.T).reshape(n, 2, n, 2)
        la, sg = U, 1.0
        dy = jnp.zeros((n, 2))
        lp = lU
        for (lo, hi), k in zip(((0, c.nup), (c.nup, n)), s.k):
            Y = X[lo:hi]
            ph = Y @ k.T
            C, S = jnp.cos(ph), jnp.sin(ph)
            m = hi - lo
            one = jnp.ones((m, 1))
            zz = jnp.zeros((m, 1))
            M = jnp.concatenate([one, C, S], 1)
            a, b = jnp.linalg.slogdet(M)
            A = jnp.linalg.inv(M)
            la = la + b
            sg = sg * a
            d1 = [jnp.concatenate([zz, -S * k[:, a_], C * k[:, a_]], 1) @ A for a_ in (0, 1)]
            hh = lambda e, f: jnp.sum(jnp.concatenate([zz, -C * k[:, e] * k[:, f], -S * k[:, e] * k[:, f]], 1) * A.T, 1)
            g = Gm[lo:hi, :, lo:hi, :]
            gi = jnp.arange(m)
            F1 = jnp.stack([jnp.diagonal(q) for q in d1], 1)
            dy = dy.at[lo:hi].set(F1)
            lp = lp + jnp.sum(F1 * LX[lo:hi]) + jnp.sum(hh(0, 0) * g[gi, 0, gi, 0] + hh(1, 1) * g[gi, 1, gi, 1] + 2 * hh(0, 1) * g[gi, 0, gi, 1])
            for e in (0, 1):
                for f in (0, 1):
                    lp = lp - jnp.sum(d1[e] * d1[f].T * g[:, e, :, f])
        g = gU + dy.reshape(D) @ Jm
        if 'f0' in p:
            O, gO, lO = s.extra_lap(p, x, X, J, LX, Gm)
            if 'cl' in p:
                o_, g_, l_ = s.lifts_lap(p, X, Gm)
                O, gO, lO = O + o_, gO + g_.reshape(D) @ Jm, lO + l_ + jnp.sum(g_ * LX)
            q = 1 + O
            la = la + jnp.log(jnp.abs(q))
            lp = lp + lO / q - jnp.sum(gO * gO) / q**2
            g = g + gO / q
        return la, g, lp


def ewald_fn(c):
    """Ewald energy per configuration, lengths in bohr; same formula as the verifier, cheaper splitting table"""
    import sys

    sys.path.insert(0, os.environ.get('VERIFIER', '/home/user/verifier_src'))
    from qrec_verify.continuum import Ewald, make_cell

    return Ewald.build(make_cell(2, c.lattice, c.nup, c.n - c.nup, c.rs).A).energy_fn(c.n)


def eloc_fn(m):
    V = ewald_fn(m.c)
    rs2 = m.c.rs**2

    def f(p, x):
        la, g, l = m.lap(p, x)
        return -0.5 * (l + jnp.sum(g * g)) / rs2 + V(x), la

    return f
