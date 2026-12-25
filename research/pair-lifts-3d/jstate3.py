"""Smooth Slater-Jastrow-backflow state for balanced closed shells in a cube (3D electron gas, Gamma), with closed-form gradient and
Laplacian, and the same state multiplied by a factor made of its own local energy.  3D counterpart of research/fixed-node-26/jstate.py.
Positions in units of rs, energies in microhartree per electron.  Every pair function is periodic and smooth away from contact.

tau(d)   = sum_a (v + v^2/6 + 2 v^3/45)/k^2,  v = 1 - cos k d_a,  k = 2 pi/L:  r^2/2 near contact, periodic
g_w      = exp(-tau/w^2),  s_a = d tau/d d_a,  R = sqrt(2 tau)
log psi  = U + log|det M(y)|
U        = sum_pairs [cusp R e^{-R^2} + sum_w u_w g_w] + shells of |rho_q|^2 (charge, spin) + cap(three-electron field)
y_i      = x_i + sum_j [sum_w h_w g_w s_ij + flow k sin k d_ij],   M_ij = sum_q w_q cos q.(y_i - y_j)
log psi' = log psi - T A(x + drift for S/2),  A = w tanh(q/w),  q = (E_L - m)/(1 + |grad log psi|^2/c)"""
import os, itertools, numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
NL = 96  # room for classes of lifts
A0 = .2  # softening of contacts inside the factor, in rs
FW = np.array([.48, .68, .95, 1.35]); PW = np.array([.34, .48, .68, .95, 1.35, 1.9, 2.7])  # field and pair widths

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
def ewald(L, D, al=None, mmax=60):
    """neutral pair potential (rs = 1) at separations D"""
    from scipy.special import erfc
    al = al or 6. / L; k = 2 * np.pi / L; V = np.full(len(D), -np.pi / al**2 / L**3)
    for a in itertools.product((-1, 0, 1), repeat=3): q = np.sqrt(((D + L * np.array(a))**2).sum(1)); V += erfc(al * q) / q
    w = waves(mmax); q2 = k * k * (w**2).sum(1); return V + np.cos(k * D @ w.T) @ (8 * np.pi / L**3 * np.exp(-q2 / 4 / al**2) / q2)
def madelung(L, mmax=60):
    """energy per electron of a charge with its own images"""
    from scipy.special import erfc
    al = 6. / L; k = 2 * np.pi / L; v = -al / np.sqrt(np.pi) - np.pi / al**2 / L**3 / 2
    for a in itertools.product((-1, 0, 1), repeat=3):
        if any(a): q = L * np.sqrt(sum(b * b for b in a)); v += .5 * erfc(al * q) / q
    q2 = k * k * (waves(mmax)**2).sum(1); return v + (4 * np.pi / L**3 * np.exp(-q2 / 4 / al**2) / q2).sum()

class Cell:
    def __init__(s, N, rs, vm=26, reach=None):
        s.N, s.U, s.rs = N, N // 2, float(rs); s.L = (4 * np.pi * N / 3)**(1 / 3); s.k = 2 * np.pi / s.L; s.K = 5e5 / N / rs**2; sp = np.arange(N) < s.U
        s.same = (sp[:, None] == sp) * (1 - np.eye(N)); s.anti = 1. * (sp[:, None] != sp); s.sig = np.where(sp, 1., -1.); s.eye = np.eye(N); s.cusp = rs * (s.same / 4 + s.anti / 2)
        w = waves(20); m = (w**2).sum(1); s.occ = w[:(s.U - 1) // 2]; u = np.unique(m); s.sh = w[m <= u[7]]; s.shi = np.searchsorted(u, (s.sh**2).sum(1)); top = (s.occ**2).sum(1).max()
        assert (m <= top).sum() == len(s.occ), "not a closed shell"
        left = [q for q in u if q > top][:3]; s.pair = w[np.isin(m, left)]; s.pi = np.searchsorted(left, (s.pair**2).sum(1)); s.orb = np.concatenate([[[0, 0, 0]], s.occ, s.pair]) * s.k
        s.add_lifts(reach or int(os.environ.get("REACH", 8 if N < 20 else 6)))
        # potential = 1/sqrt(2 tau) + a smooth remainder in cosine stars, fitted once to the exact sum
        s.vw = waves(vm); mm = (s.vw**2).sum(1); star = [tuple(sorted(map(abs, q))) for q in s.vw.tolist()]; names = sorted(set(star)); ix = np.array([names.index(q) for q in star])
        D = np.random.default_rng(0).random((6000, 3)) * s.L; D[:1500] *= .15; v = 1 - np.cos(s.k * D); y = ewald(s.L, D) - 1 / near(v, s.k)
        c = np.cos(s.k * D @ s.vw.T); A = np.stack([c[:, ix == i].sum(1) for i in range(len(names))] + [np.ones(len(D))], 1); q = np.linalg.lstsq(A[::2], y[::2], rcond=None)[0]; s.verr = np.abs(A[1::2] @ q - y[1::2]).max(); s.vc = q[ix]
        s.v0 = q[-1] * N * (N - 1) / 2 + N * madelung(s.L) - s.vc.sum() * N / 2

    def add_lifts(s, reach):
        """two electrons of opposite spin go from occupied waves a, b to empty waves A, B with A + B = a + b.  One class per energy, shells, momentum transfer, and whether a + b = 0"""
        n2 = lambda w: int((np.asarray(w)**2).sum()); s.occupied = np.array([[0, 0, 0]] + [t * q for q in s.occ for t in (1, -1)]); top = n2(s.occupied[-1]); w = np.array([q for q in itertools.product(range(-7, 8), repeat=3) if top < n2(q) <= 2 * top + reach]); w = w[np.lexsort((*w.T, (w**2).sum(1)))]; ix = {tuple(q): i for i, q in enumerate(w)}; rows, keys = [], []
        for a, p in enumerate(s.occupied):
            for b, q in enumerate(s.occupied):
                e = n2(p) + n2(q)
                for A, x in enumerate(w):
                    B = ix.get(tuple(p + q - x)); d = -1 if B is None else n2(x) + n2(w[B]) - e
                    if B is not None and d <= reach: u, v = (n2(p), n2(x)), (n2(q), n2(w[B])); rows.append((a, A, b, B)); keys.append((d, *min((u, v), (v, u)), n2(x - p), int(not (p + q).any())))
        s.classes = sorted(set(keys)); assert len(s.classes) <= NL, len(s.classes); rows = np.array(rows); used = np.unique(rows[:, [1, 3]]); s.empty = w[used]; new = np.searchsorted(used, rows[:, [1, 3]]); at = {q: i for i, q in enumerate(s.classes)}; s.lifts = np.c_[rows[:, 0], new[:, 0], rows[:, 2], new[:, 1], [at[q] for q in keys]]
def init(): z = np.zeros; return dict(u=z((7, 2)), h=z((7, 2)), p=z(4), ps=z(4), fg=z((4, 2)), fv=z((4, 3)), ft=z((4, 3)), fs=z(8), f0=z(()), orb=z(3), flow=z(2), lift=z(NL))

def pairs(C, x):
    k = C.k; d = x[:, None] - x[None]; sn, cs = jnp.sin(k * d), jnp.cos(k * d); v = 1 - cs; q = 1 + v / 3 + 2 * v * v / 15; q1 = 1 / 3 + 4 * v / 15
    s0 = sn * q / k; s1 = cs * q + sn * sn * q1; s2 = k * sn * (-q + 3 * cs * q1 + sn * sn * 4 / 15); tau = (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2
    return sn, cs, J(tau, s0, s1.sum(-1)), [J(s0[..., a], s1[..., a, None] * np.eye(3)[a], s2[..., a]) for a in range(3)]
def near(v, k): return (2 * (v * (1 + v / 6 + 2 * v * v / 45 + v**3 / 70 + 8 * v**4 / 1575 + 4 * v**5 / 2079)).sum(-1))**.5 / k  # distance to high order in v = 1 - cos
def cap(a, c): z = 1 + (a / c)**6; return a * z**(-1 / 6), z**(-7 / 6), -7 * (a / c)**5 / c * z**(-13 / 6)      # c = 1.5 at 14 electrons, in proportion to N

def local(C, P, x, a0=0.):
    """x (N,3) -> dict: log|psi|, sign, gradient (N,3), Laplacian of the log, squared gradient, potential, local energy.
    a0 > 0: contact softened over that distance, R = sqrt(2 tau + a0^2), with the 1/r of the potential softened so that it still cancels.
    Then E is smooth everywhere except at the zeros"""
    N, U, k = C.N, C.U, C.k; off = 1 - C.eye; ch = np.stack([C.same, C.anti], -1); sn, cs, t, X = pairs(C, x); G = {}
    for w in PW: b = -1 / w**2; e = jnp.exp(b * t.v); G[w] = t.fn(e, b * e, b * b * e)
    gs = J(*(jnp.stack([getattr(G[w], a) for w in PW], n) for a, n in (("v", -1), ("g", -2), ("l", -1))))
    lj = lambda c: J((gs.v * c).sum(-1), jnp.einsum("ijwa,ijw->ija", gs.g, c), (gs.l * c).sum(-1)); by = lambda c: C.same * c[0] + C.anti * c[1]
    # positive factor: pairs
    R = jnp.sqrt(2 * t.v + C.eye + a0**2); e = jnp.exp(-R * R); u = lj(jnp.einsum("wc,ijc->ijw", P["u"], ch)) + t.fn(R * e, e * (1 / R - 2 * R), e * (-1 / R**3 - 4 / R + 4 * R)) * C.cusp
    val = .5 * (u.v * off).sum(); gr = (u.g * off[..., None]).sum(1); lap = (u.l * off).sum()
    # shells of density waves
    ph = k * x @ C.sh.T; co, si = jnp.cos(ph), jnp.sin(ph); q2 = k * k * (C.sh**2).sum(1); S = []
    for sg in (jnp.ones(N), C.sig): a, b = sg @ co, sg @ si; S.append((a * a + b * b - N, 2 * sg[:, None] * (b * co - a * si), 2 * q2 * (N - a * a - b * b)))
    for (v, g, l), c in zip(S, (P["p"], P["ps"])): c = jnp.concatenate([c, jnp.zeros(4)])[C.shi]; val += v @ c; gr += k * (g * c) @ C.sh; lap += l @ c
    # capped three-electron field: squares of summed vectors and quadrupoles without the two-electron part
    fs = P["fs"][C.shi]; a = P["f0"] + S[0][0] @ fs; ga = k * (S[0][1] * fs) @ C.sh; la = S[0][2] @ fs; r3 = np.sqrt(3.); XX = [q * q for q in X]; ss = XX[0] + XX[1] + XX[2]
    T = [r3 * (X[0] * X[1]), r3 * (X[1] * X[2]), r3 * (X[0] * X[2]), (r3 / 2) * (XX[0] + (-1.) * XX[1]), XX[2] + (-.5) * (XX[0] + XX[1])]
    for l, w in enumerate(FW):
        g = G[w]; gg = g * g * ss; pq = g * by(P["fg"][l]) + gg * (-2 * by(P["fv"][l])) + gg * ss * (-2 * by(P["ft"][l])); a += .5 * (pq.v * off).sum(); ga += (pq.g * off[..., None]).sum(1); la += (pq.l * off).sum()
        for basis, c in ((X, P["fv"][l]), (T, P["ft"][l])):
            M = jnp.array([[c[0], c[2]], [c[2], c[1]]]); h = [g * b for b in basis]; hv, hg, hl = jnp.stack([b.v for b in h]), jnp.stack([b.g for b in h]), jnp.stack([b.l for b in h])
            Z = jnp.einsum("mij,ijs->mis", hv, ch); W = 2 * Z @ M; w_ = jnp.einsum("mis,ijs->mij", W, ch); a += .5 * (W * Z).sum(); z = jnp.einsum("mij,mija->ija", w_, hg); ga += z.sum(1) - z.sum(0); D = jnp.einsum("mija,ijs->misa", hg, ch)
            la += 2 * (w_ * hl).sum() + 2 * ((hg**2).sum((0, -1)) * by((M[0, 0], M[1, 1]))).sum() + 2 * jnp.einsum("misa,st,mita->", D, M, D)
    f, f1, f2 = cap(a, 1.5 * C.N / 14); val += f; gr += f1 * ga; lap += f1 * la + f2 * (ga * ga).sum()
    # moved positions
    g = lj(jnp.einsum("wc,ijc->ijw", P["h"], ch)); fl = P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off
    bf = [g * X[a] + J(k * sn[..., a], (k * k * cs[..., a, None]) * np.eye(3)[a], -k**3 * sn[..., a]) * fl for a in range(3)]
    y = x + jnp.stack([(b.v * off).sum(1) for b in bf], -1); ly = 2 * jnp.stack([(b.l * off).sum(1) for b in bf], -1); D = jnp.stack([b.g * off[..., None] for b in bf], 1)  # (i, alpha, j, beta)
    Jm = (-D + (D.sum(2) + jnp.eye(3))[:, :, None] * C.eye[:, None, :, None]).reshape(3 * N, 3 * N)
    wt = jnp.concatenate([jnp.ones(1), 2 * jnp.ones(len(C.occ)), 2 * P["orb"][C.pi]]); th = y @ C.orb.T; co, si = jnp.cos(th), jnp.sin(th); cu, su, cd, sd = co[:U], si[:U], co[U:], si[U:]
    q = C.orb; qq = q[:, :, None] * q[:, None]; M = (cu * wt) @ cd.T + (su * wt) @ sd.T; B = jnp.linalg.inv(M); sgn, ld = jnp.linalg.slogdet(M)
    Mg = jnp.einsum("iq,qa,jq->aij", cu * wt, q, sd) - jnp.einsum("iq,qa,jq->aij", su * wt, q, cd); Mh = -jnp.einsum("iq,qab,jq->abij", cu * wt, qq, cd) - jnp.einsum("iq,qab,jq->abij", su * wt, qq, sd)
    MB = Mg @ B; BM = B @ Mg; MBM = jnp.einsum("aik,bkj->abij", MB, Mg); I = jnp.eye(U); Gy = jnp.concatenate([jnp.einsum("aii->ia", MB), -jnp.einsum("aii->ia", BM)])
    uu = jnp.einsum("ji,abij->iab", B, Mh)[:, :, None] * I[:, None, :, None] - jnp.einsum("aik,bki->iakb", MB, MB); dd = jnp.einsum("ji,abij->jab", B, Mh)[:, :, None] * I[:, None, :, None] - jnp.einsum("bjl,alj->jalb", BM, BM)
    ud = jnp.einsum("ji,abij->iajb", B, MBM - Mh); Hy = jnp.concatenate([jnp.concatenate([uu, ud], 2), jnp.concatenate([ud.transpose(2, 3, 0, 1), dd], 2)], 0).reshape(3 * N, 3 * N)
    val += ld; gr += (Gy.ravel() @ Jm).reshape(N, 3); lap += (Gy * ly).sum() + ((Hy @ Jm) * Jm).sum()
    # energy
    ph = k * x @ C.vw.T; r_ = jnp.where(a0 > 0, R, near(1 - cs + C.eye[..., None], k)); V = .5 * (off / r_ + off * a0**2 / r_**3 * (C.same / 4 + C.anti / 2)).sum() + .5 * ((jnp.cos(ph).sum(0)**2 + jnp.sin(ph).sum(0)**2) @ C.vc) + C.v0; V = 1e6 / N * V / C.rs; g2 = (gr * gr).sum()
    return dict(val=val, sign=sgn, grad=gr, lap=lap, V=V, g2=g2, E=V - C.K * (lap + g2))
def value(C, P, x, a0=0.): return local(C, P, x, a0)["val"]  # XLA drops what the value doesn't need
def drift(C, g, t): v = (g * g).sum(-1, keepdims=True); return 4 * C.K * t * g / (1 + jnp.sqrt(1 + 4 * C.K * t * v))
def factor(C, P, S, D, x, o=None):
    """A read S/2 along the drift path; D = (w, m, c).  Built from the softened state, so that it is smooth at contact"""
    o = local(C, P, x, A0) if o is None else o; q = local(C, P, x + drift(C, o["grad"], S / 2), A0); return D[0] * jnp.tanh((q["E"] - D[1]) / (1 + q["g2"] / D[2]) / D[0])
def lift_sum(C, c, y):
    """S of the pair lifts at the moved positions; the determinants are multiplied by 1 + S"""
    R = [];
    for z in (y[:C.U], y[C.U:]): R.append(jnp.linalg.solve(jnp.exp(1j * C.k * z @ C.occupied.T), jnp.exp(1j * C.k * z @ C.empty.T)))
    a, A, b, B, q = C.lifts.T; return ((R[0][a, A] * R[1][b, B]).real * c[q]).sum()
