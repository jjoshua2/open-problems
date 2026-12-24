"""2D electron gas (closed shells, equal spins or one spin, square cell, Gamma point): a Slater-Jastrow-backflow state
that carries its own local energy.

    log psi = log|phi_a(x)| - T u / (1 + (u / w)^2),   u = E_b(x_mid) - (1 - s(x_mid)) (n_b(x_mid) - h) - m
    x_mid   = x + K T0 [grad U_b(x) + s(x) grad log|D|(x)],   K = 5e5 / (N rs^2)
    s       = 1 / (1 + (sum_i |grad_i log|D||^4)^(1/2) / c)

phi_a = exp(U_a) D and phi_b = exp(U_b) D are explicit states with the same determinant D, so they share their zeros.
E_b is the local energy of phi_b, written out in closed form, and x_mid the point to which phi_b drifts in the time
T0 / 2.  Its gradient, its Laplacian and the drift are part of the formula of psi, so psi is an ordinary explicit
function of the positions and any program can differentiate it.  At a zero of D, grad log|D| and the part
n_b = -K (lap D + 2 grad U_b . grad D) / D of E_b diverge; s goes to zero there, so that the drift stays finite and n_b
is replaced by the constant h, smoothly.
Positions inside are in units of rs, energies in microhartree per electron.

    U   = sum_pairs [ cusp r exp(-r^2) + sum_w u_w g_w + ripples, r = sqrt(2 tau) ]
          + sum_shells (p_s |rho_q|^2 + ps_s |sigma_q|^2) + cap(field)
    g_w = exp(-tau / w^2) with a periodic tau ~ r^2 / 2, so nothing is cut off at half the box
    ripples = sum_n ur_n L_n(q) exp(-q / 2), q = 2 tau / .75^2, n = 1 .. 12, L_n the Laguerre polynomials: the pair
          function of a dense liquid oscillates with the distance between neighbours
    D   = det_ij sum_q o_q cos q.(y_i - y_j)  (i up, j down; with one spin the determinant of the filled plane waves)
    y_i = x_i + sum_j sum_w h_w g_w s_ij + long-wave flow

The pair potential inside E_b is 1 / sqrt(2 tau) plus a cosine series fitted to the Ewald sum (pot_c and pot_0 in the
parameter file).  It is part of the trial state only: the Hamiltonian the state is measured with does not contain it.
"""

from math import comb, factorial

import jax
import jax.numpy as jnp
import numpy as np

PW = np.array([0.34, 0.48, 0.68, 0.95, 1.35, 1.9, 2.7])
FW = (0.48, 0.68, 0.95, 1.35)  # widths of the pair functions and of the fields
INNER = ("u", "ur", "p", "ps", "fg", "fv", "ft", "fs", "f0")  # parameters that phi_b has for itself
RW = 0.75  # width of the ripples
LAGUERRE = np.array([[(-1) ** k * comb(n, k) / factorial(k) for n in range(1, 13)] for k in range(13)])


def waves(mmax):
    w = [(a, b) for a in range(12) for b in range(-12, 13) if (a or b > 0) and a * a + b * b <= mmax]
    return np.array(sorted(w, key=lambda q: q[0] ** 2 + q[1] ** 2))


class Cell:
    def __init__(s, N, U, rs):
        s.N, s.U, s.rs, s.L = N, U, rs, np.sqrt(N * np.pi)
        s.k = 2 * np.pi / s.L
        s.K = 5e5 / N / rs**2
        up = np.arange(N) < s.U
        s.eye = np.eye(N)
        s.sig = np.where(up, 1.0, -1.0)
        s.same = (up[:, None] == up) * (1 - s.eye)
        s.anti = 1.0 * (up[:, None] != up)
        s.cusp = rs * (s.same / 3 + s.anti)
        w = waves(36)
        m = (w**2).sum(1)
        size = np.unique(m)
        s.sh = w[m <= size[7]]
        s.shi = np.searchsorted(size, (s.sh**2).sum(1))
        s.occ = w[: (s.U - 1) // 2]
        left = [q for q in size if q > (s.occ**2).sum(1).max()][:3]
        s.pair = w[np.isin(m, left)]
        s.pi = np.searchsorted(left, (s.pair**2).sum(1))
        s.orb = np.concatenate([[[0, 0]], s.occ, s.pair][: 3 if U < N else 2]) * s.k
        s.vw = waves(50)


def ripples(C, F, tau):
    """ripples of the pair function: value and first two derivatives with respect to tau"""
    if "ur" not in F:
        return 0.0, 0.0, 0.0
    a, b = LAGUERRE @ F["ur"], -1 / RW**2
    q = -2 * b * tau
    v0 = v1 = v2 = 0.0
    for n in reversed(range(13)):
        v2 = v2 * q + v1
        v1 = v1 * q + v0
        v0 = v0 * q + C.same * a[n, 0] + C.anti * a[n, 1]
    e = jnp.exp(b * tau)
    return e * v0, b * e * (v0 - 2 * v1), b * b * e * (v0 - 4 * v1 + 8 * v2)


def positive(C, F, g, x):
    """gradient and Laplacian of U: pair functions, shells and the capped three-electron field"""
    N, k = C.N, C.k
    off = 1 - C.eye
    ch = jnp.stack([C.same, C.anti], -1)
    E, s, s1, s2, tau = g
    lt = s1.sum(-1)
    ss = (s * s).sum(-1)
    b = -1 / PW**2
    mix = lambda c, n: jnp.einsum("ijk,ijk->ij", E, jnp.einsum("kc,ijc->ijk", c * (b**n)[:, None], ch))
    r = jnp.sqrt(2 * tau + C.eye)
    ex = jnp.exp(-r * r) * off * C.cusp
    c1 = ex * (1 - 2 * r * r) / r
    c2 = (ex * (-6 * r + 4 * r**3) - c1) / r**2
    r1, r2 = ripples(C, F, tau)[1:]
    f1, f2 = mix(F["u"], 1) + c1 + r1, mix(F["u"], 2) + c2 + r2
    f = (f1[..., None] * s).sum(1)
    lap = (f1 * lt + f2 * ss).sum()
    ph = k * x @ C.sh.T
    co, si = jnp.cos(ph), jnp.sin(ph)
    q2 = k * k * (C.sh**2).sum(1)
    h = []
    for z, c in ((jnp.ones(N), F["p"]), (C.sig, F["ps"])):
        a, v = z @ co, z @ si
        c = jnp.concatenate([c, jnp.zeros(8 - len(c))])[C.shi]
        h.append(a * a + v * v - N)
        f += 2 * k * (z[:, None] * (v * co - a * si) * c) @ C.sh
        lap -= (2 * q2 * h[-1]) @ c
    a, fa, la = field(C, F, E, s, h[0], ss, (s1, s2, lt, co, si, q2))
    z = 1 + (a / 1.5) ** 6
    d1 = z ** (-7 / 6)
    return f + d1 * fa, lap + d1 * la - 7 * (a / 1.5) ** 5 / 1.5 * z ** (-13 / 6) * (fa * fa).sum()


def field(C, P, E, s, shell, ss, more=None):
    """three-electron field: sums over i of products of two sums over j of g T, T = X, Y, (X^2 - Y^2) / 2, X Y.
    With `more` also its gradient and Laplacian."""
    X, Y = s[..., 0], s[..., 1]
    T = jnp.stack([X, Y, 0.5 * (X * X - Y * Y), X * Y])
    c = lambda z: C.same * z[0] + C.anti * z[1]
    wf = P["fs"][C.shi]
    a = P["f0"] + shell @ wf
    if more:
        s1, s2, lt, co, si, q2 = more
        X1, Y1, X2, Y2, O = s1[..., 0], s1[..., 1], s2[..., 0], s2[..., 1], jnp.zeros_like(X)
        one = jnp.ones(C.N)
        fa = 2 * C.k * ((one @ si * co - one @ co * si) * wf) @ C.sh
        la = -(2 * q2 * shell) @ wf
        Tx = jnp.stack([X1, O, X * X1, X1 * Y])
        Ty = jnp.stack([O, Y1, -Y * Y1, X * Y1])
        LT = jnp.stack([X2, Y2, X1 * X1 + X * X2 - Y1 * Y1 - Y * Y2, X2 * Y + X * Y2])
        qx, qy = 2 * X * X1, 2 * Y * Y1
        lss = 2 * (X1 * X1 + X * X2 + Y1 * Y1 + Y * Y2)
        ps = pq = pl = U0 = U1 = U2 = 0
    for l, w in enumerate(FW):
        b = -1 / w**2
        g = E[..., int(np.argmin(abs(PW - w)))]
        G = g * g
        cg, cv, ct = c(P["fg"][l]), c(P["fv"][l]), c(P["ft"][l])
        h = -2 * cv * ss - ct * ss * ss
        M = jnp.stack([P["fv"][l], P["fv"][l], 2 * P["ft"][l], 2 * P["ft"][l]])
        gs, gd = g * C.same, g * C.anti
        Zs, Zd = (gs * T).sum(-1), (gd * T).sum(-1)
        Ws, Wd = 2 * (M[:, 0, None] * Zs + M[:, 2, None] * Zd), 2 * (M[:, 2, None] * Zs + M[:, 1, None] * Zd)
        a += 0.5 * (cg * g + G * h).sum() + 0.5 * (Ws * Zs + Wd * Zd).sum()
        if more:
            h1 = -2 * cv - 2 * ct * ss
            ps += cg * b * g + 2 * b * G * h
            pq += G * h1
            pl += cg * g * (b * lt + b * b * ss) + G * (
                4 * b * b * h * ss
                + 2 * b * h * lt
                + 4 * b * h1 * (X * qx + Y * qy)
                - 2 * ct * (qx * qx + qy * qy)
                + h1 * lss
            )
            W = Ws[..., None] * gs + Wd[..., None] * gd
            U0 += W
            U1 += b * W
            U2 += b * b * W
            for t, v in ((Tx, X), (Ty, Y)):
                D = b * T * v + t
                Ds, Dd = gs * D, gd * D
                Ss, Sd = Ds.sum(-1), Dd.sum(-1)
                la += 2 * (
                    M[:, 0] @ ((Ds * Ds).sum((1, 2)) + (Ss * Ss).sum(1))
                    + M[:, 1] @ ((Dd * Dd).sum((1, 2)) + (Sd * Sd).sum(1))
                    + 2 * M[:, 2] @ (Ss * Sd).sum(1)
                )
    if not more:
        return a
    t = (U1 * T).sum(0)
    zx, zy = t * X + (U0 * Tx).sum(0), t * Y + (U0 * Ty).sum(0)
    fa += jnp.stack([(ps * X + pq * qx + zx).sum(1) - zx.sum(0), (ps * Y + pq * qy + zy).sum(1) - zy.sum(0)], -1)
    return a, fa, la + pl.sum() + 2 * (T * (U1 * lt + U2 * ss) + U0 * LT + 2 * U1 * (X * Tx + Y * Ty)).sum()


def determinant(C, P, y, front):
    """sign, log|D|, gradient and (not in front) second derivatives at the moved positions y.  D pairs up with down spins
    in plane waves up to three shells above the filled ones; with one spin only it is the determinant of the filled ones
    """
    N, U, o = C.N, C.U, C.orb
    th = y @ o.T
    co, si = jnp.cos(th), jnp.sin(th)
    if U == N:
        wave = jnp.concatenate([co, si[:, 1:]], 1)  # electrons in rows, waves in columns
        q = np.concatenate([o, o[1:]])
        turn = jnp.concatenate([-si, co[:, 1:]], 1)
        B = jnp.linalg.inv(wave)
        G = jnp.stack([(turn * q[:, a]) @ B for a in (0, 1)])
        grad = jnp.stack([jnp.diag(G[0]), jnp.diag(G[1])], -1)
        if front:
            return *jnp.linalg.slogdet(wave), grad, None
        same = -jnp.stack([jnp.stack([((wave * q[:, a] * q[:, c]) * B.T).sum(1) for c in (0, 1)]) for a in (0, 1)])
        H = jnp.einsum("abi,ij->iajb", same, C.eye) - jnp.einsum("aij,bji->iajb", G, G)
        return None, None, grad, H.reshape(2 * N, 2 * N)
    wt = jnp.concatenate([jnp.ones(1), 2 * jnp.ones(len(C.occ)), 2 * P["orb"][C.pi]])
    cu, su, cd, sd = co[:U], si[:U], co[U:], si[U:]
    M = (cu * wt) @ cd.T + (su * wt) @ sd.T
    B = jnp.linalg.inv(M)
    up = -((su * (B.T @ cd) - cu * (B.T @ sd)) * wt) @ o
    grad = jnp.concatenate([up, -((sd * (B @ cu) - cd * (B @ su)) * wt) @ o])
    if front:
        return *jnp.linalg.slogdet(M), grad, None
    Mg = jnp.stack([-((su * wt * o[:, a]) @ cd.T - (cu * wt * o[:, a]) @ sd.T) for a in (0, 1)])
    Mh = jnp.stack(
        [
            jnp.stack([-((cu * wt * o[:, a] * o[:, c]) @ cd.T + (su * wt * o[:, a] * o[:, c]) @ sd.T) for c in (0, 1)])
            for a in (0, 1)
        ]
    )
    MB, BM, I = Mg @ B, B @ Mg, jnp.eye(U)
    uu = jnp.einsum("ji,abij->iab", B, Mh)[:, :, None] * I[:, None, :, None] - jnp.einsum("aik,bki->iakb", MB, MB)
    dd = jnp.einsum("ji,abij->jab", B, Mh)[:, :, None] * I[:, None, :, None] - jnp.einsum("bjl,alj->jalb", BM, BM)
    ud = jnp.einsum("ji,abij->iajb", B, jnp.einsum("aik,bkj->abij", MB, Mg) - Mh)
    H = jnp.concatenate([jnp.concatenate([uu, ud], 2), jnp.concatenate([ud.transpose(2, 3, 0, 1), dd], 2)], 0)
    return None, None, grad, H.reshape(2 * N, 2 * N)


def forces(C, P, F, x, front):
    """P holds U_a and D, F holds U_b.  front: sign and log|phi_a|, grad U_b, grad log|D|.
    Otherwise: the local energy of phi_b, its part that diverges at the zeros of D, grad log|D|."""
    N, k = C.N, C.k
    d = x[:, None] - x[None]
    sn, cs = jnp.sin(k * d), jnp.cos(k * d)
    v = 1 - cs
    q = 1 + v / 3 + 2 * v * v / 15
    q1 = 1 / 3 + 4 * v / 15
    off = 1 - C.eye
    ch = jnp.stack([C.same, C.anti], -1)
    b = -1 / PW**2
    s = sn * q / k
    s1 = cs * q + sn * sn * q1
    s2 = k * sn * (-q + 3 * cs * q1 + sn * sn * 4 / 15)
    tau = (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2
    lt = s1.sum(-1)
    ss = (s * s).sum(-1)
    E = jnp.exp(tau[..., None] * b) * off[..., None]
    mix = lambda c, n: jnp.einsum("ijk,ijk->ij", E, jnp.einsum("kc,ijc->ijk", c * (b**n)[:, None], ch))
    fr, lap = positive(C, F, (E, s, s1, s2, tau), x)
    # determinant of the moved positions y and its gradient
    h0, h1 = mix(P["h"], 0), mix(P["h"], 1)
    fl = P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off
    y = x + (h0[..., None] * s + (k * sn) * fl[..., None]).sum(1)
    sign, ld, Gy, Hy = determinant(C, P, y, front)
    dg = Gy[:, None] - Gy[None]
    near = h0[..., None] * s1 + (k * k * cs) * fl[..., None]
    g = Gy + (dg * near).sum(1) + ((h1 * (dg * s).sum(-1))[..., None] * s).sum(1)
    if front:
        r = jnp.sqrt(2 * tau + C.eye)
        ph = k * x @ C.sh.T
        z = [(w @ jnp.cos(ph)) ** 2 + (w @ jnp.sin(ph)) ** 2 - N for w in (jnp.ones(N), C.sig)]
        w4 = lambda p: jnp.concatenate([p, jnp.zeros(4)])[C.shi]
        a = field(C, P, E, s, z[0], ss)
        return (
            sign,
            ld
            + 0.5 * (mix(P["u"], 0) + C.cusp * jnp.exp(-r * r) * off * r + ripples(C, P, tau)[0]).sum()
            + z[0] @ w4(P["p"])
            + z[1] @ w4(P["ps"])
            + a * (1 + (a / 1.5) ** 6) ** (-1 / 6),
            fr,
            g,
        )
    # Laplacian of log|D| = grad_y . lap y + tr(J' H J),  J = dy/dx,  H = second derivatives with respect to y
    h2 = mix(P["h"], 2)
    ly = 2 * (
        s * (h1 * lt + h2 * ss)[..., None]
        + h0[..., None] * s2
        + 2 * h1[..., None] * s * s1
        - (k**3 * sn) * fl[..., None]
    ).sum(1)
    Q = h1[..., None, None] * s[..., :, None] * s[..., None, :] + near[..., None] * jnp.eye(2)
    J = (-Q.transpose(0, 2, 1, 3) + (Q.sum(1) + jnp.eye(2))[:, :, None] * C.eye[:, None, :, None]).reshape(2 * N, 2 * N)
    nodal = -C.K * ((Gy * ly).sum() + ((Hy @ J) * J).sum() + (g * g).sum() + 2 * (fr * g).sum())
    ph = k * x @ C.vw.T
    V = (
        0.5 * (off / jnp.sqrt(2 * tau + C.eye)).sum()
        + 0.5 * ((jnp.cos(ph).sum(0) ** 2 + jnp.sin(ph).sum(0) ** 2) @ P["pot_c"])
        + P["pot_0"]
    )
    return 1e6 / N / C.rs * V - C.K * (lap + (fr * fr).sum()) + nodal, nodal, g


def build(instance):
    p = instance["params"]
    N, U = int(p["N_up"]) + int(p["N_dn"]), int(p["N_up"])
    if (
        instance["model"] != "HEG2D"
        or instance["lattice"] != "square"
        or U not in (N, N / 2)
        or p.get("twist", "Gamma") != "Gamma"
    ):
        raise ValueError("square 2D cells at Gamma with equal spins or one spin only")
    C = Cell(N, U, float(p["rs"]))

    def one(P, x):
        F = {k: P["phi_" + k] for k in INNER if "phi_" + k in P}
        T, w, m, c, h = P["D"]
        s = lambda g: 1 / (1 + jnp.sqrt(((g * g).sum(-1) ** 2).sum()) / c)
        sign, val, gu, gd = forces(C, P, F, x, True)
        E, nodal, g1 = forces(C, P, F, x + C.K * P["T0"] * (gu + s(gd) * gd), False)
        u = E - (1 - s(g1)) * (nodal - h) - m
        return sign, val - T * u / (1 + (u / w) ** 2)

    return lambda P, x: jax.vmap(lambda y: one(P, y.reshape(N, 2) / C.rs))(x)
