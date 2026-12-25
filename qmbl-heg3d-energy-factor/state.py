# Slater-Jastrow-backflow state multiplied by a factor made of its own local energy (3D electron gas, cube, Gamma, balanced closed shells).
# Prepared by an AI system (Claude).  Apache-2.0.
#
# Contract (QMBL verifier, --state jax:state.py:build): build(instance) returns apply_fn(params, x), x float64 of shape (batch, N * 3) in
# bohr with the N_up spin-up electrons first; it returns (sign, log|psi|), both of shape (batch,).
#
#   log|psi'| = U_front(x) + log|det M(y)| - T A(x),   A = w tanh(q / w),   q = (E_L[inner](x) - m) / (1 + |grad log inner|^2 / c)
#
# inner = exp(U_inner) det M(y) has the same zeros as the front.  E_L[inner] is its local energy, evaluated in closed form with contacts softened
# over a0 (cusp and Coulomb term together), so the factor is smooth and bounded, and the division makes it vanish at the zeros.
# T, w, m, c were read off samples of the inner state (w = 4 robust standard deviations of E_L, m its median, c twice the median squared gradient).
#
# In units of rs, k = 2 pi / L, tau(d) = sum_a (v + v^2/6 + 2 v^3/45)/k^2 with v = 1 - cos k d_a: periodic, smooth, r^2/2 near contact:
#   U     = sum_pairs [cusp R exp(-R^2) + sum_w u_w exp(-tau/w^2)] + shells of |rho_q|^2 (charge, spin) + cap(three-electron terms),  R = sqrt(2 tau)
#   cusps   du/dr(0) = 1/2 (unlike), 1/4 (like) per bohr
#   three-electron terms: squared sums over neighbours of exp(-tau/w^2) times a vector or a quadrupole, without their two-electron part
#   y_i   = x_i + sum_j [sum_w h_w exp(-tau/w^2) grad tau + flow k sin k d_ij],   M_ij = sum_q w_q cos q.(y_i - y_j) over occupied and three empty shells
import itertools
import numpy as np
import jax
import jax.numpy as jnp

FW = np.array([.48, .68, .95, 1.35])                     # widths of the three-electron terms, in rs
IA, IB = np.array([0, 0, 0, 1, 1, 2]), np.array([0, 1, 2, 1, 2, 2]); FULL = np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]])      # symmetric pairs of directions
J3, K3 = np.array([0, 0, 0, 1, 1, 2, 3, 3, 4, 5]), np.array([0, 1, 2, 1, 2, 2, 1, 2, 2, 2])                                 # symmetric triples: pair, direction
CUBE = np.array([[[[tuple(sorted(t)) for t in [(IA[j], IB[j], k) for j, k in zip(J3, K3)]].index(tuple(sorted((a, b, c)))) for c in range(3)] for b in range(3)] for a in range(3)])
PW = np.array([.34, .48, .68, .95, 1.35, 1.9, 2.7])      # widths of the pair terms, in rs


class J:
    """function of a pair separation: value, gradient (last axis), Laplacian"""
    def __init__(s, v, g, l): s.v, s.g, s.l = v, g, l
    def __mul__(s, o):
        if isinstance(o, J): return J(s.v * o.v, s.g * o.v[..., None] + s.v[..., None] * o.g, s.l * o.v + s.v * o.l + 2 * (s.g * o.g).sum(-1))
        o = jnp.asarray(o); return J(s.v * o, s.g * o[..., None], s.l * o)
    __rmul__ = __mul__
    def __add__(s, o): return J(s.v + o.v, s.g + o.g, s.l + o.l)
    def fn(s, f, f1, f2): return J(f, f1[..., None] * s.g, f1 * s.l + f2 * (s.g**2).sum(-1))

def waves(mmax):
    """one of each pair +-q, integer vectors with 0 < |q|^2 <= mmax, by length"""
    n = int(np.sqrt(mmax)); return np.array(sorted([w for w in itertools.product(range(-n, n + 1), repeat=3) if w > (0, 0, 0) and sum(a * a for a in w) <= mmax], key=lambda w: (sum(a * a for a in w), w)))
class Cell:
    def __init__(s, instance):
        p = instance["params"]
        if instance["model"] != "HEG3D" or instance["lattice"] != "sc" or p.get("twist", "Gamma") != "Gamma" or int(p["N_up"]) != int(p["N_dn"]): raise ValueError("this state is written for HEG3D, cubic cell, Gamma, equal spins")
        s.U = U = int(p["N_up"]); s.N = N = 2 * U; s.rs = rs = float(p["rs"]); s.L = (4 * np.pi * N / 3)**(1 / 3); s.k = 2 * np.pi / s.L; s.K = 5e5 / N / rs**2; sp = np.arange(N) < U
        s.same = (sp[:, None] == sp) * (1 - np.eye(N)); s.anti = 1. * (sp[:, None] != sp); s.sig = np.where(sp, 1., -1.); s.eye = np.eye(N); s.cusp = rs * (s.same / 4 + s.anti / 2)
        w = waves(20); m = (w**2).sum(1); s.occ = w[:(U - 1) // 2]; u = np.unique(m); s.sh = w[m <= u[7]]; s.shi = np.searchsorted(u, (s.sh**2).sum(1)); top = (s.occ**2).sum(1).max()
        if (m <= top).sum() != len(s.occ): raise ValueError("not a closed shell")
        left = [q for q in u if q > top][:3]; s.pair = w[np.isin(m, left)]; s.pi = np.searchsorted(left, (s.pair**2).sum(1)); s.orb = np.concatenate([[[0, 0, 0]], s.occ, s.pair]) * s.k; s.vw = waves(10)


def pairs(C, x):
    k = C.k; d = x[:, None] - x[None]; sn, cs = jnp.sin(k * d), jnp.cos(k * d); v = 1 - cs; q = 1 + v / 3 + 2 * v * v / 15; q1 = 1 / 3 + 4 * v / 15
    s0 = sn * q / k; s1 = cs * q + sn * sn * q1; s2 = k * sn * (-q + 3 * cs * q1 + sn * sn * 4 / 15); tau = (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2
    return sn, cs, J(tau, s0, s1.sum(-1)), (s0, s1, s2)
def cap(a, c): z = 1 + (a / c)**6; return a * z**(-1 / 6), z**(-7 / 6), -7 * (a / c)**5 / c * z**(-13 / 6)      # c = 1.5 at 14 electrons, in proportion to N


def local(C, P, F, x, a0):
    """log of the positive factor of the front state F, log|det|, sign, and squared gradient and local energy of the inner state P,
    whose contacts are softened over a0 so that its energy is smooth everywhere except at the zeros.  Both share the determinant."""
    N, U, k = C.N, C.U, C.k; off = 1 - C.eye; ch = np.stack([C.same, C.anti], -1); sn, cs, t, X = pairs(C, x); G = {}
    for w in PW: b = -1 / w**2; e = jnp.exp(b * t.v); G[w] = t.fn(e, b * e, b * b * e)
    gs = J(*(jnp.stack([getattr(G[w], a) for w in PW], n) for a, n in (("v", -1), ("g", -2), ("l", -1))))
    lj = lambda c: J((gs.v * c).sum(-1), jnp.einsum("ijwa,ijw->ija", gs.g, c), (gs.l * c).sum(-1)); by = lambda c: C.same * c[0] + C.anti * c[1]
    # positive factor of the front state: value only
    r0 = jnp.sqrt(2 * t.v + C.eye); front = .5 * ((jnp.einsum("wc,ijc,ijw->ij", F["u"], ch, gs.v) + r0 * jnp.exp(-r0 * r0) * C.cusp) * off).sum()
    # positive factor of the inner state: pairs
    R = jnp.sqrt(2 * t.v + C.eye + a0**2); e = jnp.exp(-R * R); u = lj(jnp.einsum("wc,ijc->ijw", P["u"], ch)) + t.fn(R * e, e * (1 / R - 2 * R), e * (-1 / R**3 - 4 / R + 4 * R)) * C.cusp
    gr = (u.g * off[..., None]).sum(1); lap = (u.l * off).sum()
    # shells of density waves
    ph = k * x @ C.sh.T; co, si = jnp.cos(ph), jnp.sin(ph); q2 = k * k * (C.sh**2).sum(1); S = []
    for sg in (jnp.ones(N), C.sig): a, b = sg @ co, sg @ si; S.append((a * a + b * b - N, 2 * sg[:, None] * (b * co - a * si), 2 * q2 * (N - a * a - b * b)))
    for (v, g, l), c in zip(S, (P["p"], P["ps"])): c = jnp.concatenate([c, jnp.zeros(4)])[C.shi]; gr += k * (g * c) @ C.sh; lap += l @ c
    front += S[0][0] @ jnp.concatenate([F["p"], jnp.zeros(4)])[C.shi] + S[1][0] @ jnp.concatenate([F["ps"], jnp.zeros(4)])[C.shi]; af = 0.
    # capped three-electron terms: squares of the summed vectors g s_a and quadrupoles g (s_a s_b - |s|^2 / 3), without their two-electron part.
    # Everything is contracted per electron first: with t = s, s s, s s s and derivatives, all sums over neighbours are Z = sum_j g_w t.
    ga = jnp.zeros((N, 3)); la = 0.; b = -1 / FW**2; s, s1, s2 = X; ss = (s * s).sum(-1); tl = s1.sum(-1); kap = (s * s * s1).sum(-1); sig = (s1 * s1).sum(-1)
    g = jnp.exp(t.v[..., None] * b); gc = jnp.concatenate([g * C.same[..., None], g * C.anti[..., None]], -1)  # (i, j, spin and width)
    two = s[..., IA] * s[..., IB]; basis = jnp.concatenate([s, two, two[..., J3] * s[..., K3], s1, (s1[..., :, None] * s[..., None, :]).reshape(N, N, 9)], -1); Z = jnp.swapaxes(jnp.matmul(jnp.swapaxes(basis, 1, 2), gc), 1, 2).reshape(N, 2, 4, 31)
    Z1, Z2, Z3, E1, F2 = Z[..., :3], Z[..., 3:9][..., FULL], Z[..., 9:19][..., CUBE], Z[..., 19:22], Z[..., 22:].reshape(N, 2, 4, 3, 3); I3 = np.eye(3)
    M = lambda c: jnp.stack([jnp.stack([c[:, 0], c[:, 2]]), jnp.stack([c[:, 2], c[:, 1]])]); quad = lambda A: 1.5 * A - .5 * I3 * jnp.trace(A, axis1=-2, axis2=-1)[..., None, None]
    W1 = 2 * jnp.einsum("stw,itwa->iswa", M(P["fv"]), Z1); W2 = 2 * jnp.einsum("stw,itwab->iswab", M(P["ft"]), quad(Z2)); a = .5 * ((W1 * Z1).sum() + (W2 * Z2).sum())
    af = jnp.einsum("stw,iswa,itwa->", M(F["fv"]), Z1, Z1) + jnp.einsum("stw,iswab,itwab->", M(F["ft"]), Z2, quad(Z2))
    # two-electron part, radial functions A0, A1, A2 of tau
    gg = g * g; rad = lambda c, n: jnp.where(C.same > 0, (gg * c[:, 0] * b**n).sum(-1), (gg * c[:, 1] * b**n).sum(-1)) * off
    v0, v1, v2 = [rad(P["fv"], n) for n in range(3)]; q0, q1, q2 = [rad(P["ft"], n) for n in range(3)]; a -= (v0 * ss + q0 * ss * ss).sum(); af -= (rad(F["fv"], 0) * ss + rad(F["ft"], 0) * ss * ss).sum()
    ga -= 2 * ((2 * (v1 * ss + q1 * ss * ss))[..., None] * s + (2 * v0 + 4 * q0 * ss)[..., None] * s * s1).sum(1)
    lss = 2 * (s * s2).sum(-1) + 2 * sig  # Laplacian of |s|^2
    la -= 2 * ((2 * v1 * tl + 4 * v2 * ss) * ss + v0 * lss + 8 * v1 * kap + (2 * q1 * tl + 4 * q2 * ss) * ss * ss + q0 * (2 * ss * lss + 8 * (s * s * s1 * s1).sum(-1)) + 16 * q1 * ss * kap).sum()
    # gradient and Laplacian through the sums
    w = jnp.concatenate([W1, W2.reshape(N, 2, 4, 9)], -1).reshape(N, 8, 12); r = [jnp.matmul(gc * jnp.tile(b**n, 2), w) for n in range(3)]; p0, p1, p2 = [z[..., :3] for z in r]; h0, h1, h2 = [(z[..., 3:].reshape(N, N, 3, 3) * s[..., None, :]).sum(-1) for z in r]
    dot = lambda x, y: (x * y).sum(-1); z = (dot(p1, s) + dot(h1, s))[..., None] * s + (p0 + 2 * h0) * s1; ga += z.sum(1) - z.sum(0)
    la += 2 * ((dot(p1, s) + dot(h1, s)) * tl + (dot(p2, s) + dot(h2, s)) * ss + dot(p0 + 2 * h0, s2) + 2 * dot((p1 + 2 * h1) * s, s1) + 2 * dot(r[0][..., np.array([3, 7, 11])], s1 * s1)).sum()
    la += 2 * (v2 * ss * ss + 2 * v1 * kap + v0 * sig + q2 * ss**3 + 4 * q1 * ss * kap + q0 * ((s * s + 3 * ss[..., None]) * s1 * s1).sum(-1)).sum()
    B = b[:, None, None]; D1 = B * Z2 + E1[..., None] * I3; D2 = B[..., None] * Z3 + I3[:, None, :] * F2[..., :, :, None] + I3[None, :, :] * jnp.swapaxes(F2, -1, -2)[..., :, :, None]
    la += 2 * jnp.einsum("stw,iswac,itwac->", M(P["fv"]), D1, D1) + 2 * (1.5 * jnp.einsum("stw,iswabc,itwabc->", M(P["ft"]), D2, D2) - .5 * jnp.einsum("stw,iswc,itwc->", M(P["ft"]), jnp.einsum("iswaac->iswc", D2), jnp.einsum("iswaac->iswc", D2)))
    front += cap(af, 1.5 * C.N / 14)[0]; f, f1, f2 = cap(a, 1.5 * C.N / 14); gr += f1 * ga; lap += f1 * la + f2 * (ga * ga).sum()
    # moved positions
    s0, s1, s2 = X
    g = lj(jnp.einsum("wc,ijc->ijw", P["h"], ch)); fl = P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off
    bf = [g * J(s0[..., a], s1[..., a, None] * np.eye(3)[a], s2[..., a]) + J(k * sn[..., a], (k * k * cs[..., a, None]) * np.eye(3)[a], -k**3 * sn[..., a]) * fl for a in range(3)]
    y = x + jnp.stack([(b.v * off).sum(1) for b in bf], -1); ly = 2 * jnp.stack([(b.l * off).sum(1) for b in bf], -1); D = jnp.stack([b.g * off[..., None] for b in bf], 1)  # (i, alpha, j, beta)
    Jm = (-D + (D.sum(2) + jnp.eye(3))[:, :, None] * C.eye[:, None, :, None]).reshape(3 * N, 3 * N)
    wt = jnp.concatenate([jnp.ones(1), 2 * jnp.ones(len(C.occ)), 2 * P["orb"][C.pi]]); th = y @ C.orb.T; co, si = jnp.cos(th), jnp.sin(th); cu, su, cd, sd = co[:U], si[:U], co[U:], si[U:]
    q = C.orb; qq = q[:, :, None] * q[:, None]; M = (cu * wt) @ cd.T + (su * wt) @ sd.T; B = jnp.linalg.inv(M); sgn, ld = jnp.linalg.slogdet(M)
    Mg = jnp.einsum("iq,qa,jq->aij", cu * wt, q, sd) - jnp.einsum("iq,qa,jq->aij", su * wt, q, cd); Mh = -jnp.einsum("iq,qab,jq->abij", cu * wt, qq, cd) - jnp.einsum("iq,qab,jq->abij", su * wt, qq, sd)
    MB = Mg @ B; BM = B @ Mg; MBM = jnp.einsum("aik,bkj->abij", MB, Mg); I = jnp.eye(U); Gy = jnp.concatenate([jnp.einsum("aii->ia", MB), -jnp.einsum("aii->ia", BM)])
    uu = jnp.einsum("ji,abij->iab", B, Mh)[:, :, None] * I[:, None, :, None] - jnp.einsum("aik,bki->iakb", MB, MB); dd = jnp.einsum("ji,abij->jab", B, Mh)[:, :, None] * I[:, None, :, None] - jnp.einsum("bjl,alj->jalb", BM, BM)
    ud = jnp.einsum("ji,abij->iajb", B, MBM - Mh); Hy = jnp.concatenate([jnp.concatenate([uu, ud], 2), jnp.concatenate([ud.transpose(2, 3, 0, 1), dd], 2)], 0).reshape(3 * N, 3 * N)
    gr += (Gy.ravel() @ Jm).reshape(N, 3); lap += (Gy * ly).sum() + ((Hy @ Jm) * Jm).sum()
    # energy
    ph = k * x @ C.vw.T; V = .5 * (off / R + off * a0**2 / R**3 * (C.same / 4 + C.anti / 2)).sum() + .5 * ((jnp.cos(ph).sum(0)**2 + jnp.sin(ph).sum(0)**2) @ P["vc"]) + P["v0"]; V = 1e6 / N * V / C.rs; g2 = (gr * gr).sum()
    return front, ld, sgn, g2, V - C.K * (lap + g2)


def build(instance):
    C = Cell(instance)

    def single(p, x):
        node = {k: p[k] for k in ("h", "orb", "flow", "vc", "v0")}; w, m, c, a0 = p["D"]
        front, ld, sign, g2, E = local(C, {**node, **{k: p["inner_" + k] for k in ("u", "p", "ps", "fv", "ft")}}, p, x.reshape(C.N, 3) / C.rs, a0)
        return sign, front + ld - p["T"] * w * jnp.tanh((E - m) / (1 + g2 / c) / w)

    def apply_fn(params, x):
        params = {k: jnp.asarray(v) for k, v in params.items()}
        return jax.vmap(lambda y: single(params, y))(x)

    return apply_fn
