"""Cheap form of the factor: everything the dressed state needs in one pass over the pairs, no N^3 contraction.
B = V - K (lap U_phi + |grad U_phi|^2 + 2 grad U_phi . grad log|D|): the local energy of phi = e^{U_phi} D with lap D / D left out (for plane waves it is a constant).
U_phi holds pair functions and |rho_q|^2 shells only; D is the determinant of the state in front, so the zeros are shared by construction.
"""

import numpy as np, jax, jax.numpy as jnp, jstate as js

PHI = dict(u=(7, 2), p=(4,), ps=(4,))


def forces(C, P, F, x, value=True, complete=False):
    """P: parameters of the state in front; F: u, p, ps of phi.  Returns log|psi_theta| and sign (if value), grad log phi, |grad log phi|^2, B, and with complete=True the exact local energy E of phi"""
    N, U, k = C.N, C.U, C.k
    d = x[:, None] - x[None]
    sn, cs = jnp.sin(k * d), jnp.cos(k * d)
    v = 1 - cs
    q = 1 + v / 3 + 2 * v * v / 15
    q1 = 1 / 3 + 4 * v / 15
    off = 1 - C.eye
    s = sn * q / k
    s1 = cs * q + sn * sn * q1
    tau = (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2
    lt = s1.sum(-1)
    ss = (s * s).sum(-1)
    b = -1 / js.PW**2
    E = jnp.exp(tau[..., None] * b) * off[..., None]
    ch = jnp.stack([C.same, C.anti], -1)
    mix = lambda c, n: jnp.einsum("ijk,ijk->ij", E, jnp.einsum("kc,ijc->ijk", c * (b**n)[:, None], ch))
    r = jnp.sqrt((lambda e: (e * e).sum(-1))(d - C.L * jnp.round(d / C.L)) + C.eye)
    e = d - C.L * jnp.round(d / C.L)
    ex = jnp.exp(-r * r) * off
    c1 = C.cusp * ex * (1 - 2 * r * r) / r
    c2 = C.cusp * ex * (-6 * r + 4 * r**3)
    # phi: force and Laplacian of its pair and shell part
    f1, f2 = mix(F["u"], 1), mix(F["u"], 2)
    fr = (f1[..., None] * s + c1[..., None] * e).sum(1)
    lap = (f1 * lt + f2 * ss + c2 + c1).sum()
    ph = k * x @ C.sh.T
    co, si = jnp.cos(ph), jnp.sin(ph)
    q2 = k * k * (C.sh**2).sum(1)
    rho = [(g, g @ co, g @ si) for g in (jnp.ones(N), C.sig)]
    sh = [a * a + bb * bb - N for _, a, bb in rho]
    w4 = lambda p: jnp.concatenate([p, jnp.zeros(4)])[C.shi]
    for (g, a, bb), S, c in zip(rho, sh, (w4(F["p"]), w4(F["ps"]))):
        fr += 2 * k * (g[:, None] * (bb * co - a * si) * c) @ C.sh
        lap += (2 * q2 * (-S)) @ c
    if "fg" in F:
        a, ga, la = field_all(
            C, F, E, s, s1, k * sn * (-q + 3 * cs * q1 + sn * sn * 4 / 15), lt, ss, (rho[0], sh[0], q2, co, si)
        )
        z = 1 + (a / 1.5) ** 6
        d1 = z ** (-7 / 6)
        fr += d1 * ga
        lap += d1 * la - 7 * (a / 1.5) ** 5 / 1.5 * z ** (-13 / 6) * (ga * ga).sum()
    # determinant of moved positions and its gradient
    h0, h1 = mix(P["h"], 0), mix(P["h"], 1)
    fl = P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off
    y = x + (h0[..., None] * s + (k * sn) * fl[..., None]).sum(1)
    wt = jnp.concatenate([jnp.ones(1), 2 * jnp.ones(len(C.occ)), 2 * P["orb"][C.pi]])
    th = y @ C.orb.T
    co, si = jnp.cos(th), jnp.sin(th)
    cu, su, cd, sd = co[:U], si[:U], co[U:], si[U:]
    M = (cu * wt) @ cd.T + (su * wt) @ sd.T
    Bi = jnp.linalg.inv(M)
    Gu = -((su * (Bi.T @ cd) - cu * (Bi.T @ sd)) * wt) @ C.orb
    Gd = -((sd * (Bi @ cu) - cd * (Bi @ su)) * wt) @ C.orb
    Gy = jnp.concatenate([Gu, Gd])
    dg = Gy[:, None] - Gy[None]
    g = (
        Gy
        + (dg * (h0[..., None] * s1 + (k * k * cs) * fl[..., None])).sum(1)
        + ((h1 * (dg * s).sum(-1))[..., None] * s).sum(1)
    )
    pc = k * x @ C.vw.T
    V = (
        0.5 * (off / jnp.sqrt(2 * tau + C.eye)).sum()
        + 0.5 * ((jnp.cos(pc).sum(0) ** 2 + jnp.sin(pc).sum(0) ** 2) @ C.vc)
        + C.v0
    )
    out = dict(
        gu=fr,
        gd=g,
        grad=fr + g,
        g2=((fr + g) ** 2).sum(),
        B=1e6 / N / C.rs * V - C.K * (lap + (fr * fr).sum() + 2 * (fr * g).sum()),
    )
    if (
        complete
    ):  # lap log|D| = grad_y . lap y + tr(J' H J), J = dy/dx, H = second derivatives of log|D| with respect to the moved positions
        h2 = mix(P["h"], 2)
        s2 = k * sn * (-q + 3 * cs * q1 + sn * sn * 4 / 15)
        ly = 2 * (
            s * (h1 * lt + h2 * ss)[..., None]
            + h0[..., None] * s2
            + 2 * h1[..., None] * s * s1
            - (k**3 * sn) * fl[..., None]
        ).sum(1)
        Q = h1[..., None, None] * s[..., :, None] * s[..., None, :] + (
            h0[..., None] * s1 + (k * k * cs) * fl[..., None]
        )[..., None] * jnp.eye(
            2
        )  # d(displacement of i by j)_a / dx_i,b
        J = (-Q.transpose(0, 2, 1, 3) + (Q.sum(1) + jnp.eye(2))[:, :, None] * C.eye[:, None, :, None]).reshape(
            2 * N, 2 * N
        )
        o = C.orb
        Mg = jnp.stack([-((su * wt * o[:, a]) @ cd.T - (cu * wt * o[:, a]) @ sd.T) for a in (0, 1)])
        Mh = jnp.stack(
            [
                jnp.stack(
                    [-((cu * wt * o[:, a] * o[:, b_]) @ cd.T + (su * wt * o[:, a] * o[:, b_]) @ sd.T) for b_ in (0, 1)]
                )
                for a in (0, 1)
            ]
        )
        MB, BM, BT, I = Mg @ Bi, Bi @ Mg, Bi.T, jnp.eye(U)
        dia = jnp.einsum("ij,abij->iab", BT, Mh), jnp.einsum("ij,abij->jab", BT, Mh)
        uu = dia[0][:, :, None] * I[:, None, :, None] - jnp.einsum("aik,bki->iakb", MB, MB)
        dd = dia[1][:, :, None] * I[:, None, :, None] - jnp.einsum("bjl,alj->jalb", BM, BM)
        ud = jnp.einsum("ij,abij->iajb", BT, jnp.einsum("aik,bkj->abij", MB, Mg) - Mh)
        Hy = jnp.concatenate(
            [jnp.concatenate([uu, ud], 2), jnp.concatenate([ud.transpose(2, 3, 0, 1), dd], 2)], 0
        ).reshape(2 * N, 2 * N)
        out["E"] = out["B"] - C.K * ((Gy * ly).sum() + ((Hy @ J) * J).sum() + (g * g).sum())
    if value:
        sg, ld = jnp.linalg.slogdet(M)
        u = mix(P["u"], 0) + C.cusp * ex * r
        out.update(
            sign=sg,
            val=ld + 0.5 * u.sum() + sh[0] @ w4(P["p"]) + sh[1] @ w4(P["ps"]) + field(C, P, E, s, ss, sh[0], off),
        )
    return out


def field(C, P, E, s, ss, sh, off):
    """capped three-electron field of the state in front (value only)"""
    X, Y = s[..., 0], s[..., 1]
    T1, T2 = 0.5 * (X * X - Y * Y), X * Y
    ch = jnp.stack([C.same, C.anti], -1)
    a = P["f0"] + sh @ P["fs"][C.shi]
    c = lambda z: C.same * z[0] + C.anti * z[1]
    ix = [int(np.argmin(abs(js.PW - w))) for w in js.FW]
    for l, i in enumerate(ix):
        g = E[..., i]
        g2 = g * g * ss
        a += 0.5 * (g * c(P["fg"][l]) - 2 * g2 * c(P["fv"][l]) - g2 * ss * c(P["ft"][l])).sum()
        for fs, c3 in (((X, Y), P["fv"][l]), ((T1, T2), 2 * P["ft"][l])):
            A = jnp.array([[c3[0], c3[2]], [c3[2], c3[1]]])
            for t in fs:
                Z = jnp.einsum("ij,ijc->ic", g * t, ch)
                a += ((Z @ A) * Z).sum()
    return a * (1 + (a / 1.5) ** 6) ** (-1 / 6)


def field_all(C, P, E, s, s1, s2, lt, ss, rho):
    """three-electron field: value, gradient (N,2) and Laplacian.  Fields h = g T with T = X, Y, (X^2 - Y^2)/2, X Y"""
    N, k = C.N, C.k
    X, Y, X1, Y1, X2, Y2 = s[..., 0], s[..., 1], s1[..., 0], s1[..., 1], s2[..., 0], s2[..., 1]
    O = jnp.zeros_like(X)
    (g_, ca, sa), sh, q2, co, si = rho
    wf = P["fs"][C.shi]
    a = P["f0"] + sh @ wf
    ga = 2 * k * ((sa * co - ca * si) * wf) @ C.sh
    la = (2 * q2 * (-sh)) @ wf
    T = jnp.stack([X, Y, 0.5 * (X * X - Y * Y), X * Y])
    Tx = jnp.stack([X1, O, X * X1, X1 * Y])
    Ty = jnp.stack([O, Y1, -Y * Y1, X * Y1])
    LT = jnp.stack([X2, Y2, X1 * X1 + X * X2 - Y1 * Y1 - Y * Y2, X2 * Y + X * Y2])
    sT = X * Tx + Y * Ty
    qx, qy = 2 * X * X1, 2 * Y * Y1
    lss = 2 * (X1 * X1 + X * X2 + Y1 * Y1 + Y * Y2)
    sq = X * qx + Y * qy
    qq = qx * qx + qy * qy
    ps = pq = pl = 0
    U0 = U1 = U2 = 0
    c = lambda z: C.same * z[0] + C.anti * z[1]
    for l, w in enumerate(js.FW):
        b = -1 / w**2
        g = E[..., int(np.argmin(abs(js.PW - w)))]
        G = g * g
        cg, cv, ct = c(P["fg"][l]), c(P["fv"][l]), c(P["ft"][l])
        h = -2 * cv * ss - ct * ss * ss
        h1 = -2 * cv - 2 * ct * ss
        a += 0.5 * (cg * g + G * h).sum()
        ps += cg * b * g + 2 * b * G * h
        pq += G * h1
        pl += cg * g * (b * lt + b * b * ss) + G * (
            4 * b * b * h * ss + 2 * b * h * lt + 4 * b * h1 * sq - 2 * ct * qq + h1 * lss
        )
        M = jnp.stack([P["fv"][l], P["fv"][l], 2 * P["ft"][l], 2 * P["ft"][l]])
        gs, gd = g * C.same, g * C.anti
        Zs, Zd = (gs * T).sum(-1), (gd * T).sum(-1)
        Ws, Wd = 2 * (M[:, 0, None] * Zs + M[:, 2, None] * Zd), 2 * (M[:, 2, None] * Zs + M[:, 1, None] * Zd)
        a += 0.5 * (Ws * Zs + Wd * Zd).sum()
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
    t = (U1 * T).sum(0)
    zx, zy = t * X + (U0 * Tx).sum(0), t * Y + (U0 * Ty).sum(0)
    ga += jnp.stack([(ps * X + pq * qx + zx).sum(1) - zx.sum(0), (ps * Y + pq * qy + zy).sum(1) - zy.sum(0)], -1)
    return a, ga, la + pl.sum() + 2 * (T * (U1 * lt + U2 * ss) + U0 * LT + 2 * U1 * sT).sum()


def pack(C, P, F):
    """constants and parameters for cheap.h"""
    P, F = ({k: np.asarray(v, float) for k, v in q.items()} for q in (P, F))
    wt = np.concatenate([np.ones(1), 2 * np.ones(len(C.occ)), 2 * P["orb"][C.pi]])
    return np.concatenate(
        [
            [C.L, C.k, C.rs, len(C.sh), len(C.orb), len(C.vw), C.v0],
            F["u"].ravel(),
            P["h"].ravel(),
            F["p"],
            F["ps"],
            P["flow"],
            -1 / js.PW**2,
            np.c_[C.sh, C.shi].ravel(),
            np.c_[C.orb, wt].ravel(),
            np.c_[C.vw, C.vc].ravel(),
            np.r_[1, np.c_[F["fg"], F["fv"], F["ft"]].ravel(), F["fs"], F["f0"]] if "fg" in F else [0],
        ]
    )
