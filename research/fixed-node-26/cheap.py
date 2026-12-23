"""Cheap form of the factor: everything the dressed state needs in one pass over the pairs, no N^3 contraction.
B = V - K (lap U_phi + |grad U_phi|^2 + 2 grad U_phi . grad log|D|): the local energy of phi = e^{U_phi} D with lap D / D left out (for plane waves it is a constant).
U_phi holds pair functions and |rho_q|^2 shells only; D is the determinant of the state in front, so the zeros are shared by construction."""
import numpy as np, jax, jax.numpy as jnp, jstate as js
PHI = dict(u=(7, 2), p=(4,), ps=(4,))
def forces(C, P, F, x, value=True):
    """P: parameters of the state in front; F: u, p, ps of phi.  Returns log|psi_theta| and sign (if value), grad log phi, |grad log phi|^2, B"""
    N, U, k = C.N, C.U, C.k; d = x[:, None] - x[None]; sn, cs = jnp.sin(k * d), jnp.cos(k * d); v = 1 - cs; q = 1 + v / 3 + 2 * v * v / 15; q1 = 1 / 3 + 4 * v / 15; off = 1 - C.eye
    s = sn * q / k; s1 = cs * q + sn * sn * q1; tau = (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2; lt = s1.sum(-1); ss = (s * s).sum(-1)
    b = -1 / js.PW**2; E = jnp.exp(tau[..., None] * b) * off[..., None]; ch = jnp.stack([C.same, C.anti], -1); mix = lambda c, n: jnp.einsum("ijk,ijk->ij", E, jnp.einsum("kc,ijc->ijk", c * (b**n)[:, None], ch))
    r = jnp.sqrt((lambda e: (e * e).sum(-1))(d - C.L * jnp.round(d / C.L)) + C.eye); e = d - C.L * jnp.round(d / C.L); ex = jnp.exp(-r * r) * off; c1 = C.cusp * ex * (1 - 2 * r * r) / r; c2 = C.cusp * ex * (-6 * r + 4 * r**3)
    # phi: force and Laplacian of its pair and shell part
    f1, f2 = mix(F["u"], 1), mix(F["u"], 2); fr = (f1[..., None] * s + c1[..., None] * e).sum(1); lap = (f1 * lt + f2 * ss + c2 + c1).sum()
    ph = k * x @ C.sh.T; co, si = jnp.cos(ph), jnp.sin(ph); q2 = k * k * (C.sh**2).sum(1); rho = [(g, g @ co, g @ si) for g in (jnp.ones(N), C.sig)]; sh = [a * a + bb * bb - N for _, a, bb in rho]; w4 = lambda p: jnp.concatenate([p, jnp.zeros(4)])[C.shi]
    for (g, a, bb), S, c in zip(rho, sh, (w4(F["p"]), w4(F["ps"]))): fr += 2 * k * (g[:, None] * (bb * co - a * si) * c) @ C.sh; lap += (2 * q2 * (-S)) @ c
    # determinant of moved positions and its gradient
    h0, h1 = mix(P["h"], 0), mix(P["h"], 1); fl = P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off; y = x + (h0[..., None] * s + (k * sn) * fl[..., None]).sum(1)
    wt = jnp.concatenate([jnp.ones(1), 2 * jnp.ones(len(C.occ)), 2 * P["orb"][C.pi]]); th = y @ C.orb.T; co, si = jnp.cos(th), jnp.sin(th); cu, su, cd, sd = co[:U], si[:U], co[U:], si[U:]; M = (cu * wt) @ cd.T + (su * wt) @ sd.T; Bi = jnp.linalg.inv(M)
    Gu = -((su * (Bi.T @ cd) - cu * (Bi.T @ sd)) * wt) @ C.orb; Gd = -((sd * (Bi @ cu) - cd * (Bi @ su)) * wt) @ C.orb; Gy = jnp.concatenate([Gu, Gd]); dg = Gy[:, None] - Gy[None]
    g = Gy + (dg * (h0[..., None] * s1 + (k * k * cs) * fl[..., None])).sum(1) + ((h1 * (dg * s).sum(-1))[..., None] * s).sum(1)
    pc = k * x @ C.vw.T; V = .5 * (off / jnp.sqrt(2 * tau + C.eye)).sum() + .5 * ((jnp.cos(pc).sum(0)**2 + jnp.sin(pc).sum(0)**2) @ C.vc) + C.v0
    out = dict(grad=fr + g, g2=((fr + g)**2).sum(), B=1e6 / N / C.rs * V - C.K * (lap + (fr * fr).sum() + 2 * (fr * g).sum()))
    if value: sg, ld = jnp.linalg.slogdet(M); u = mix(P["u"], 0) + C.cusp * ex * r; out.update(sign=sg, val=ld + .5 * u.sum() + sh[0] @ w4(P["p"]) + sh[1] @ w4(P["ps"]) + field(C, P, E, s, ss, sh[0], off))
    return out
def field(C, P, E, s, ss, sh, off):
    """capped three-electron field of the state in front (value only)"""
    X, Y = s[..., 0], s[..., 1]; T1, T2 = .5 * (X * X - Y * Y), X * Y; ch = jnp.stack([C.same, C.anti], -1); a = P["f0"] + sh @ P["fs"][C.shi]; c = lambda z: C.same * z[0] + C.anti * z[1]; ix = [int(np.argmin(abs(js.PW - w))) for w in js.FW]
    for l, i in enumerate(ix):
        g = E[..., i]; g2 = g * g * ss; a += .5 * (g * c(P["fg"][l]) - 2 * g2 * c(P["fv"][l]) - g2 * ss * c(P["ft"][l])).sum()
        for fs, c3 in (((X, Y), P["fv"][l]), ((T1, T2), 2 * P["ft"][l])):
            A = jnp.array([[c3[0], c3[2]], [c3[2], c3[1]]])
            for t in fs: Z = jnp.einsum("ij,ijc->ic", g * t, ch); a += ((Z @ A) * Z).sum()
    return a * (1 + (a / 1.5)**6)**(-1 / 6)
def pack(C, P, F):
    """constants and parameters for cheap.h"""
    P, F = ({k: np.asarray(v, float) for k, v in q.items()} for q in (P, F)); wt = np.concatenate([np.ones(1), 2 * np.ones(len(C.occ)), 2 * P["orb"][C.pi]])
    return np.concatenate([[C.L, C.k, C.rs, len(C.sh), len(C.orb), len(C.vw), C.v0], F["u"].ravel(), P["h"].ravel(), F["p"], F["ps"], P["flow"], -1 / js.PW**2, np.c_[C.sh, C.shi].ravel(), np.c_[C.orb, wt].ravel(), np.c_[C.vw, C.vc].ravel()])
