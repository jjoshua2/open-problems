"""Smooth Slater-Jastrow-backflow state for balanced closed shells in a square cell, with closed-form gradient and Laplacian, and the same state dressed
with its own local energy.  Positions in units of rs.  Every pair function is infinitely differentiable away from contact (no cut at half the box).

log psi  = U + log|det M(y)|
U        = sum_pairs [cusp r e^{-r^2} + sum_w a_w g_w + ripples, r = sqrt(2 tau)] + shells of |rho_q|^2 (charge, spin) + cap(three-electron field),  g_w = exp(-tau/w^2), tau ~ r^2/2 periodic
ripples  = sum_n c_n L_n(q) e^{-q/2}, q = 2 tau / .75^2, n = 1 .. 12 (Laguerre polynomials): the pair function of a dense liquid oscillates with the distance between neighbours
y_i      = x_i + sum_j sum_w h_w g_w s_ij + long-wave flow,  M_ij = sum_q w_q cos q.(y_i - y_j)
log psi' = log psi - T A(x + drift for T/2),  A = w tanh(q/w),  q = (E_L - m)/(1 + |grad log psi|^2/c)"""

from math import comb, factorial

import numpy as np, jax, jax.numpy as jnp

jax.config.update("jax_enable_x64", True)
FW = np.array([0.48, 0.68, 0.95, 1.35])
PW = np.array([0.34, 0.48, 0.68, 0.95, 1.35, 1.9, 2.7])  # field and pair widths
RW, RN = 0.75, 12  # width and number of the ripples
LAGUERRE = np.array([[(-1) ** k * comb(n, k) / factorial(k) for n in range(1, RN + 1)] for k in range(RN + 1)])


def ripples(C, c, tau):
    """ripples of the pair function with coefficients c (n, like or unlike spins): value and first two derivatives in tau"""
    a, b = LAGUERRE @ c, -1 / RW**2
    q = -2 * b * tau
    v0 = v1 = v2 = 0
    for n in reversed(range(RN + 1)):
        v2 = v2 * q + v1
        v1 = v1 * q + v0
        v0 = v0 * q + C.same * a[n, 0] + C.anti * a[n, 1]
    e = jnp.exp(b * tau)
    return e * v0, b * e * (v0 - 2 * v1), b * b * e * (v0 - 4 * v1 + 8 * v2)


class J:  # function of a pair separation: value, two slopes, Laplacian
    __slots__ = ("v", "a", "b", "l")

    def __init__(s, v, a, b, l):
        s.v, s.a, s.b, s.l = v, a, b, l

    def __mul__(s, o):
        return (
            J(
                s.v * o.v,
                s.a * o.v + s.v * o.a,
                s.b * o.v + s.v * o.b,
                s.l * o.v + s.v * o.l + 2 * (s.a * o.a + s.b * o.b),
            )
            if isinstance(o, J)
            else J(s.v * o, s.a * o, s.b * o, s.l * o)
        )

    __rmul__ = __mul__

    def __add__(s, o):
        return J(s.v + o.v, s.a + o.a, s.b + o.b, s.l + o.l)

    def fn(s, f, f1, f2):
        return J(f, f1 * s.a, f1 * s.b, f1 * s.l + f2 * (s.a**2 + s.b**2))


def stack(js):
    return J(*(jnp.stack([getattr(j, k) for j in js], -1) for k in "vabl"))


def waves(mmax):
    w = [(a, b) for a in range(0, 12) for b in range(-12, 13) if (a or b > 0) and a * a + b * b <= mmax]
    return sorted(w, key=lambda q: q[0] ** 2 + q[1] ** 2)


def ewald(L, D, al=None):
    """exact neutral pair potential (rs = 1) at separations D and the constant per electron"""
    from scipy.special import erfc

    al = 3.2 / L
    k = 2 * np.pi / L
    r = np.arange(-2, 3) * L
    V = -2 * np.sqrt(np.pi) / al / L**2 * np.ones(len(D))
    for a in r:
        for b in r:
            q = np.hypot(D[:, 0] + a, D[:, 1] + b)
            V += erfc(al * q) / q
    for a, b in waves(36):
        q = k * np.hypot(a, b)
        V += 4 * np.pi * erfc(q / (2 * al)) / q / L**2 * np.cos(k * (a * D[:, 0] + b * D[:, 1]))
    return V


class Cell:
    def __init__(s, N, rs, up=None, vm=50):
        s.N, s.U, s.rs = N, N // 2 if up is None else up, rs
        s.pairing = (
            2 * s.U == N
        )  # one pairing matrix between the spins, otherwise one matrix of plane waves for each spin
        s.L = np.sqrt(N * np.pi)
        s.k = 2 * np.pi / s.L
        s.K = 5e5 / N / rs**2
        sp = np.arange(N) < s.U
        s.same = (sp[:, None] == sp) * (1 - np.eye(N))
        s.anti = 1.0 * (sp[:, None] != sp)
        s.sig = np.where(sp, 1.0, -1.0)
        s.eye = np.eye(N)
        s.cusp = rs * (s.same / 3 + s.anti)
        w = np.array(waves(36))
        m = (w**2).sum(1)
        s.occ = w[: (s.U - 1) // 2]
        u = np.unique(m)
        s.sh = w[m <= u[7]]
        s.shi = np.searchsorted(u, (s.sh**2).sum(1))
        left = [q for q in u if q > (s.occ**2).sum(1).max()][:3]
        s.pair = w[np.isin(m, left)]
        s.pi = np.searchsorted(left, (s.pair**2).sum(1))
        s.orb = np.concatenate([[[0, 0]], s.occ, *([s.pair] if s.pairing else [])]) * s.k
        # potential = 1/sqrt(2 tau) + smooth remainder in cosines, fitted once to the exact sum
        s.vw = np.array(waves(vm))
        g = (np.arange(48) + 0.5) / 48 * s.L
        D = np.stack(np.meshgrid(g, g), -1).reshape(-1, 2)
        q = 1 - np.cos(s.k * D)
        tau = (q * (1 + q / 6 + 2 * q * q / 45)).sum(1) / s.k**2
        y = ewald(s.L, D) - 1 / np.sqrt(2 * tau)
        A = np.c_[np.cos(s.k * D @ s.vw.T), np.ones(len(D))]
        c = np.linalg.lstsq(A, y, rcond=None)[0]
        s.vc = c[:-1]
        s.verr = np.abs(A @ c - y).max()
        s.v0 = c[-1] * N * (N - 1) / 2 + N * cls_madelung(s.L) - s.vc.sum() * N / 2


def cls_madelung(L):
    from scipy.special import erfc

    al = 3.2 / L
    k = 2 * np.pi / L
    v = -al / np.sqrt(np.pi) - np.sqrt(np.pi) / al / L**2
    for a in range(-2, 3):
        for b in range(-2, 3):
            if a or b:
                q = np.hypot(a, b) * L
                v += 0.5 * erfc(al * q) / q
    for a, b in waves(36):
        q = k * np.hypot(a, b)
        v += 2 * np.pi * erfc(q / (2 * al)) / q / L**2
    return v


def determinant(C, P, y, second=False):
    """plane waves at the moved positions y: sign, log|D|, its gradient (N, 2) and, if asked for, its second derivatives (2N, 2N)"""
    N, U, o = C.N, C.U, C.orb
    th = y @ o.T
    co, si = jnp.cos(th), jnp.sin(th)
    if not C.pairing:
        sign, log, grads, hess = 1.0, 0.0, [], jnp.zeros((2 * N, 2 * N))
        for a, b in ((0, U), (U, N)):
            if a == b:
                continue
            n = (b - a - 1) // 2
            c, s, q = co[a:b, 1 : n + 1], si[a:b, 1 : n + 1], o[1 : n + 1]
            M = jnp.concatenate([jnp.ones((b - a, 1)), c, s], 1)
            B = jnp.linalg.inv(M)
            sg, ld = jnp.linalg.slogdet(M)
            sign, log = sign * sg, log + ld
            Bc, Bs = B[1 : n + 1], B[n + 1 :]
            D = jnp.stack(
                [(c * q[:, i]) @ Bs - (s * q[:, i]) @ Bc for i in (0, 1)]
            )  # derivative of the rows times the inverse
            grads.append(jnp.einsum("aii->ia", D))
            if second:
                h = -jnp.einsum("aij,bji->iajb", D, D)
                t = c * Bc.T + s * Bs.T
                h -= jnp.einsum("iq,qa,qb->iab", t, q, q)[:, :, None] * jnp.eye(b - a)[:, None, :, None]
                hess = hess.at[2 * a : 2 * b, 2 * a : 2 * b].set(h.reshape(2 * (b - a), 2 * (b - a)))
        return sign, log, jnp.concatenate(grads), hess
    wt = jnp.concatenate([jnp.ones(1), 2 * jnp.ones(len(C.occ)), 2 * P["orb"][C.pi]])
    cu, su, cd, sd = co[:U], si[:U], co[U:], si[U:]
    M = (cu * wt) @ cd.T + (su * wt) @ sd.T
    B = jnp.linalg.inv(M)
    sign, log = jnp.linalg.slogdet(M)
    Gu = -((su * (B.T @ cd) - cu * (B.T @ sd)) * wt) @ o
    Gd = -((sd * (B @ cu) - cd * (B @ su)) * wt) @ o
    if not second:
        return sign, log, jnp.concatenate([Gu, Gd]), None
    Mg = jnp.stack([-((su * wt * o[:, a]) @ cd.T - (cu * wt * o[:, a]) @ sd.T) for a in (0, 1)])
    curve = lambda a, b: -((cu * wt * o[:, a] * o[:, b]) @ cd.T + (su * wt * o[:, a] * o[:, b]) @ sd.T)
    Mh = jnp.stack([jnp.stack([curve(a, b) for b in (0, 1)]) for a in (0, 1)])
    MB, BM, BT, I = Mg @ B, B @ Mg, B.T, jnp.eye(U)
    uu = jnp.einsum("ij,abij->iab", BT, Mh)[:, :, None] * I[:, None, :, None] - jnp.einsum("aik,bki->iakb", MB, MB)
    dd = jnp.einsum("ij,abij->jab", BT, Mh)[:, :, None] * I[:, None, :, None] - jnp.einsum("bjl,alj->jalb", BM, BM)
    ud = jnp.einsum("ij,abij->iajb", BT, jnp.einsum("aik,bkj->abij", MB, Mg) - Mh)
    hess = jnp.concatenate([jnp.concatenate([uu, ud], 2), jnp.concatenate([ud.transpose(2, 3, 0, 1), dd], 2)], 0)
    return sign, log, jnp.concatenate([Gu, Gd]), hess.reshape(2 * N, 2 * N)


def init():
    z = np.zeros
    return dict(
        u=z((7, 2)),
        ur=z((RN, 2)),
        h=z((7, 2)),
        p=z(8),
        ps=z(8),
        fg=z((4, 2)),
        fv=z((4, 3)),
        ft=z((4, 3)),
        fs=z(8),
        f0=z(()),
        orb=z(3),
        flow=z(2),
    )


def local(C, P, x):
    """x (N,2) -> dict: log|psi|, sign, gradient (N,2), Laplacian of the log, local energy (uHa/e)"""
    N, U, k = C.N, C.U, C.k
    d = x[:, None] - x[None]
    sn, cs = jnp.sin(k * d), jnp.cos(k * d)
    v = 1 - cs
    q = 1 + v / 3 + 2 * v * v / 15
    q1 = 1 / 3 + 4 * v / 15
    off = 1 - C.eye
    s0 = sn * q / k
    s1 = cs * q + sn * sn * q1
    s2 = k * sn * (-q + 3 * cs * q1 + sn * sn * 4 / 15)
    tau = (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2
    O = jnp.zeros_like(tau)
    t = J(tau, s0[..., 0], s0[..., 1], s1.sum(-1))
    X, Y = J(s0[..., 0], s1[..., 0], O, s2[..., 0]), J(s0[..., 1], O, s1[..., 1], s2[..., 1])
    G = {}
    for w in PW:
        b = -1 / w**2
        e = jnp.exp(b * tau)
        G[w] = t.fn(e, b * e, b * b * e)
    ch = jnp.stack([C.same, C.anti], -1)
    # --- positive factor: pairs
    r = jnp.sqrt(2 * tau + C.eye)  # periodic distance
    ex = jnp.exp(-r * r)
    c1 = ex * (1 - 2 * r * r) / r
    c2 = (ex * (-6 * r + 4 * r**3) - c1) / r**2
    pg = stack([G[w] for w in PW])
    cu = jnp.einsum("kc,ijc->ijk", P["u"], ch)
    lj = lambda j, c: J(*((getattr(j, a) * c).sum(-1) for a in "vabl"))
    u = lj(pg, cu) + t.fn(r * ex, c1, c2) * C.cusp
    if "ur" in P:
        u = u + t.fn(*ripples(C, P["ur"], tau))
    val = 0.5 * (u.v * off).sum()
    gr = jnp.stack([(u.a * off).sum(1), (u.b * off).sum(1)], -1)
    lap = (u.l * off).sum()
    # shells
    ph = k * x @ C.sh.T
    co, si = jnp.cos(ph), jnp.sin(ph)
    q2 = k * k * (C.sh**2).sum(1)
    shg, shv, shl = [], [], []
    for sg in (jnp.ones(N), C.sig):
        a, b = sg @ co, sg @ si
        shv.append(a * a + b * b - N)
        shg.append(2 * sg[:, None] * (b * co - a * si))
        shl.append(2 * q2 * (N - a * a - b * b))
    pc, ps = P["p"][C.shi], P["ps"][C.shi]
    for c, i in ((pc, 0), (ps, 1)):
        val += shv[i] @ c
        gr += k * (shg[i] * c) @ C.sh
        lap += shl[i] @ c
    # capped three-electron field
    fs = P["fs"][C.shi]
    a = P["f0"] + shv[0] @ fs
    ga = k * (shg[0] * fs) @ C.sh
    la = shl[0] @ fs
    ss = X * X + Y * Y
    T1, T2 = 0.5 * (X * X + (-1.0) * (Y * Y)), X * Y
    for l, w in enumerate(FW):
        g = G[w]
        g2 = g * g
        g2s = g2 * ss
        c = lambda z: C.same * z[0] + C.anti * z[1]
        pq = g * c(P["fg"][l]) + g2s * (-2 * c(P["fv"][l])) + g2s * ss * (-c(P["ft"][l]))
        a += 0.5 * (pq.v * off).sum()
        ga += jnp.stack([(pq.a * off).sum(1), (pq.b * off).sum(1)], -1)
        la += (pq.l * off).sum()
        for hs, m, c in (((g * X, g * Y), 1.0, P["fv"][l]), ((g * T1, g * T2), 2.0, P["ft"][l])):
            M = m * jnp.array([[c[0], c[2]], [c[2], c[1]]])
            for h in hs:
                Z = jnp.einsum("ij,ijs->is", h.v, ch)
                W = 2 * Z @ M
                w_ = jnp.einsum("is,ijs->ij", W, ch)
                a += 0.5 * (W * Z).sum()
                D = jnp.stack([h.a, h.b], -1)
                z = w_[..., None] * D
                ga += z.sum(1) - z.sum(0)
                S = jnp.einsum("ija,ijs->isa", D, ch)
                la += (
                    2 * (w_ * h.l).sum()
                    + 2 * jnp.einsum("ija,ija,ij->", D, D, C.same * M[0, 0] + C.anti * M[1, 1])
                    + 2 * jnp.einsum("isa,st,ita->", S, M, S)
                )
    z = 1 + (a / 1.5) ** 6
    c1 = z ** (-7 / 6)
    c2 = -7 * (a / 1.5) ** 5 / 1.5 * z ** (-13 / 6)
    val += a * z ** (-1 / 6)
    gr += c1 * ga
    lap += c1 * la + c2 * (ga * ga).sum()
    # --- moved positions
    ch_ = jnp.einsum("kc,ijc->ijk", P["h"], ch)
    g = lj(pg, ch_)
    fl = P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off
    bf = [g * X, g * Y]
    bf = [
        b
        + J(
            k * sn[..., i] * fl,
            (k * k * cs[..., i] * fl) * (i == 0),
            (k * k * cs[..., i] * fl) * (i == 1),
            -(k**3) * sn[..., i] * fl,
        )
        for i, b in enumerate(bf)
    ]
    xi = jnp.stack([(b.v * off).sum(1) for b in bf], -1)
    ly = 2 * jnp.stack([(b.l * off).sum(1) for b in bf], -1)
    D = jnp.stack([jnp.stack([b.a * off, b.b * off], -1) for b in bf], 1)  # (i, alpha, j, beta)
    D = D.reshape(N, 2, N, 2)
    Jm = -D + (D.sum(2) + jnp.eye(2))[:, :, None] * C.eye[:, None, :, None]
    y = x + xi
    sgn, ld, Gy, Hy = determinant(C, P, y, True)
    Jm = Jm.reshape(2 * N, 2 * N)
    lu = lap
    gs = (Gy.ravel() @ Jm).reshape(N, 2)
    ls = (Gy * ly).sum() + ((Hy @ Jm) * Jm).sum()
    val += ld
    gr += gs
    lap += ls
    # --- energy
    ph = k * x @ C.vw.T
    V = (
        0.5 * (off / jnp.sqrt(2 * tau + C.eye)).sum()
        + 0.5 * ((jnp.cos(ph).sum(0) ** 2 + jnp.sin(ph).sum(0) ** 2) @ C.vc)
        + C.v0
    )
    V = 1e6 / N * V / C.rs
    g2 = (gr * gr).sum()
    return dict(
        val=val, sign=sgn, grad=gr, lap=lap, V=V, g2=g2, E=V - C.K * (lap + g2), B=V - C.K * (lu + g2 - (gs * gs).sum())
    )  # B: E without lap D / D, no N^3 contraction


def value(C, P, x):
    return local(C, P, x)["val"]  # XLA drops what the value doesn't need


def drift(C, g, t):
    v = (g * g).sum(-1, keepdims=True)
    return 4 * C.K * t * g / (1 + jnp.sqrt(1 + 4 * C.K * t * v))


def action(C, P, D, x, o=None):
    """T A(x_mid); D = dict(T, w, m, c)"""
    o = local(C, P, x) if o is None else o
    q = local(C, P, x + drift(C, o["grad"], D["T"] / 2))
    return D["T"] * D["w"] * jnp.tanh((q["E"] - D["m"]) / (1 + q["g2"] / D["c"]) / D["w"])
