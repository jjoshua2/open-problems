"""log psi of the response state in JAX, double precision: the same quantity as fast_host.cpp, for a GPU.
psi(x) = J(x) det[R(x) Phi] (c0 + c . f(x)), f from the local entries of G = b Phi (R Phi)^-1 R g.
A configuration near one whose matrices are kept differs by R' = R + U P of rank r <= 2 C + 4 (C sites whose fields or
state change, at most 4 electrons whose row changes), so with S = 1 + P Phi W^-1 U
    det W' = det W det S,   G' = G + (b Phi W^-1 U) S^-1 P (g - Phi W^-1 R g).
Kept matrices (N electrons, 2 L orbitals): T = (Phi W^-1)^T, Bt = (b Phi W^-1)^T, Q = g - Phi W^-1 R g."""
import functools, numpy as np
import jax, jax.numpy as jnp
from jax import lax
jax.config.update("jax_enable_x64", True)

def _tables():
    kind = lambda x: 0 if x == 0 else 2 if x == 3 else 1
    FL = (0, 2, 1, 3); EV = np.zeros((4, 4), int); AS = EV.copy(); OD = EV.copy(); OS = np.zeros((4, 4)); HT = np.zeros((2, 4, 4), int)
    for a in range(4):
        for b in range(4):
            p, q, same = kind(a), kind(b), a == b; lo, hi = min(p, q), max(p, q)
            EV[a, b] = (5 if same else 6) if p == q == 1 else 0 if hi == 0 else 1 if (lo, hi) == (0, 2) else 2 if lo == 2 else 3 if lo == 0 else 4
            AS[a, b] = (8 if same else 9) if p == q == 1 else p * 3 + q - 1 if p * 3 + q > 4 else p * 3 + q
            sa, sb = {1: 1, 2: -1}.get(a, 0), {1: 1, 2: -1}.get(b, 0)
            if p == q == 1: OD[a, b], OS[a, b] = 4 if same else 5, sb
            elif q == 1: OD[a, b], OS[a, b] = 0 if p == 0 else 1, sb
            elif p == 1: OD[a, b], OS[a, b] = 2 if q == 0 else 3, sa
            HT[0, a, b], HT[1, a, b] = a * 4 + b, FL[a] * 4 + FL[b]
    return EV, AS, OD, OS, HT

NTOT = 128
class Model:
    def __init__(self, d):
        self.L, self.N = L, N = int(d["L"]), int(d["N"]); self.M = 2 * L; self.ns = d["nbS"].shape[1]; self.KB = d["nbB"].shape[1]; K = d["nb"].shape[1]
        nsh, ncl = int(d["nsh"]), int(d["ncl"]); coef = np.asarray(d["coef"], float); EV, AS, OD, OS, HT = _tables()
        cft = np.zeros((ncl, nsh, 4, 4, 16)); O = (0, 7, 14, 21, 28, 38, 44, 54, 64)
        for y in range(ncl):
            for h in range(nsh):
                c = coef[(y * nsh + h) * NTOT:][:NTOT]
                for a in range(4):
                    for b in range(4):
                        o = cft[y, h, a, b]
                        for e in range(9): o[e] = c[O[e] + (EV[a, b] if e < 4 else OD[a, b] if e in (5, 8) else AS[a, b])]
                        o[5] *= OS[a, b]; o[8] *= OS[a, b]
                        if h:
                            for q in range(2):
                                t = HT[q, a, b]; o[9 + 3 * q], o[10 + 3 * q], o[11 + 3 * q] = c[70 + t], c[86 + t], c[102 + t]
                            o[15] = c[118 + AS[a, b]]
        nb, nbB = d["nb"], d["nbB"]; rnb = [[] for _ in range(L)]; rB = [[] for _ in range(L)]
        for i in range(L):
            for k in range(K): rnb[nb[i, k]].append(i)
            for k in range(self.KB): rB[nbB[i, k]].append((i, k))
        if len({len(r) for r in rB}) != 1: raise ValueError("the hopping range differs between sites")
        self.c0 = float(d["c0"]); self.U = float(d["U"]); g = np.asarray(d["g"], float).reshape(L, L)
        p = dict(cft=cft[np.asarray(d["ycl"])][:, np.asarray(d["shS"])[0]], nb=nb, nbB=nbB, rBi=np.array([[q[0] for q in r] for r in rB]), rBd=np.array([[q[1] for q in r] for r in rB]),
                 nbS=d["nbS"], eta=d["eta"], Phi=d["Phi"], bPhi=np.asarray(d["bPhi"]).reshape(2 * L, N), gg=np.block([[g, 0 * g], [0 * g, g]]), B=np.asarray(d["B"]).reshape(2, L, self.KB, 2, 4),
                 h0=np.asarray(d["h0"]).reshape(2, L, 4), h=np.asarray(d["h"]).reshape(2, L, K, 4, 4), e0=np.asarray(d["e0"]).reshape(2, L, 4), e=np.asarray(d["e"]).reshape(2, L, K, 4, 4),
                 w=d["w"], u=d["u"], v=d["v"], t0=d["t0"], t=np.asarray(d["t"]).reshape(L, K, 4, 4))
        self.back = np.asarray(d["shS"])[1]
        # sites whose fields or tables can change when sites a and b change: a, b and their neighbours, each once, padded with L
        self.nb_of = np.array([sorted(set(r)) for r in rnb]); self.p = {k: jnp.asarray(np.asarray(v)) for k, v in p.items()}
    def csites(self, a, b, C):      # numpy, (n,) -> (n, C)
        x = np.concatenate([a[:, None], b[:, None], self.nb_of[a], self.nb_of[b]], 1); x = np.sort(x, 1); x[:, 1:][x[:, 1:] == x[:, :-1]] = self.L; x = np.sort(x, 1)
        if C < x.shape[1] and (x[:, C:] < self.L).any(): return None
        return x[:, :C]

# ---- one configuration (vmapped below); s: codes 0..3 per site, bit 0 up (first spin block of the code), bit 1 down
_q = jnp.array([-1., 0., 0., 1.]); _z = jnp.array([0., 1., -1., 0.]); _p = jnp.array([1., 0., 0., 1.])

def fields(m, p, s, sites=None):
    """exp(field) and spin mixing at the given sites, (2, n)."""
    i = jnp.arange(m.L) if sites is None else sites; si = s[i]; sj = s[p["nb"][i]]; k = jnp.arange(sj.shape[1])
    f = lambda a0, a: a0[:, i, si] + a[:, i[:, None], k[None], si[:, None], sj].sum(-1)
    return jnp.exp(f(p["h0"], p["h"])), f(p["e0"], p["e"])

def contract(m, p, G, s):
    """c . f from G[d, 2 sc + sa, i] = <c~+ at (partner d of i, sc), c~ at (i, sa)>."""
    j = p["nbS"]; L = m.L; i = jnp.arange(L); z = 0.; u = G[0]; ei = p["eta"]
    for d in range(m.ns):
        jd = j[:, d]; c = p["cft"][i, d, s, s[jd]].T; B = G[d]; h = u[:, jd]; A = G[int(m.back[d])][:, jd]; ej = ei[jd]; ee = ei * ej
        ni, zi, xi, yi = u[0] + u[3], u[0] - u[3], ei * (u[2] + u[1]), ei * (u[2] - u[1]); nj, zj, xj, yj = h[0] + h[3], h[0] - h[3], ej * (h[2] + h[1]), ej * (h[2] - h[1])
        p0, p1, p2, p3 = A[0] * B[0], A[1] * B[2], A[2] * B[1], A[3] * B[3]; q0, q1, q2, q3 = A[3] * B[0], A[2] * B[2], A[1] * B[1], A[0] * B[3]
        y = (c[0] * (ni * nj - (p0 + p1 + p2 + p3)) + c[1] * (zi * zj - (p0 - p1 - p2 + p3)) + c[2] * (xi * xj - ee * (q0 + q1 + q2 + q3)) + c[3] * (-yi * yj - ee * (q0 - q1 - q2 + q3))
             + c[4] * (ni * xj - ej * (A[1] * B[0] + A[0] * B[2] + A[3] * B[1] + A[2] * B[3])) + c[5] * (ni * zj - (p0 - p1 + p2 - p3)) + c[6] * ni + c[7] * xi + c[8] * zi)
        if d: y = y + (c[9] * B[0] + c[10] * (B[0] * u[3] - u[2] * B[1]) + c[11] * (B[0] * h[3] - B[2] * h[1]) + c[12] * B[3] + c[13] * (B[3] * u[0] - u[1] * B[2]) + c[14] * (B[3] * h[0] - B[1] * h[2]) + c[15] * (B[0] * B[3] - B[2] * B[1]))
        z = z + y.sum()
    return z

def fresh(m, p, s):
    """Everything kept for a configuration, from scratch. Rows: electrons in order of (spin, site), so the sign is the sorted one."""
    L, N, M = m.L, m.N, m.M; occ = jnp.concatenate([s & 1, s >> 1]); at = jnp.nonzero(occ, size=N)[0]; t, i = at // L, at % L; k = jnp.arange(N)
    D, X = fields(m, p, s); j = p["nbB"][i]; v = p["B"][t[:, None], i[:, None], jnp.arange(m.KB)[None], (s[i] == 3).astype(int)[:, None], s[j]] * D[t[:, None], j]
    R = jnp.zeros((N, M)).at[k[:, None], t[:, None] * L + j].add(v).at[k[:, None], (1 - t)[:, None] * L + j].add(v * X[t[:, None], j])
    W = R @ p["Phi"]; lu, piv = jax.scipy.linalg.lu_factor(W); di = jnp.diagonal(lu); lw = jnp.log(jnp.abs(di)).sum(); sg = jnp.prod(jnp.sign(di)) * jnp.where((piv != k).sum() % 2, -1., 1.)
    Wi = jax.scipy.linalg.lu_solve((lu, piv), jnp.eye(N)); Wi = Wi + Wi @ (jnp.eye(N) - W @ Wi); T = (p["Phi"] @ Wi).T; Bt = (p["bPhi"] @ Wi).T; Rg = R @ p["gg"]; Q = p["gg"] - T.T @ Rg
    bG = Bt.T @ Rg; ii = jnp.arange(L); jj = p["nbS"].T; G = jnp.stack([bG[c * L + jj, a * L + ii[None]] for c in (0, 1) for a in (0, 1)], 1)
    q, z, x = _q[s], _z[s], _p[s]; fq, fs, fp = p["w"] @ q, p["u"] @ z, p["v"] @ x
    lj = .5 * (q @ fq + z @ fs + x @ fp) + p["t0"][ii, s].sum() + p["t"][ii[:, None], jnp.arange(p["nb"].shape[1])[None], s[:, None], s[p["nb"]]].sum()
    return dict(s=s, T=T, Bt=Bt, Q=Q, G=G, D=D, X=X, idx=jnp.full(M, N).at[at].set(k), l=lj + lw, sg=sg, cs=contract(m, p, G, s), fq=fq, fs=fs, fp=fp)

def sums(m, p, c):
    """For many moves away from one configuration: over the rows of an occupied orbital (t, i) near site j, sum of B(.., state of j) T."""
    L = m.L; s = c["s"]; t = jnp.arange(2)[:, None, None]; i = p["rBi"][None]; k = c["idx"][t * L + i]; b = p["B"][t, i, p["rBd"][None], (s[i] == 3).astype(int)]        # (2, L, KB, 4)
    U = jnp.zeros((2, L, 4, m.N + 1)).at[t[..., None], jnp.arange(L)[None, :, None, None], jnp.arange(4)[None, None, None], k[..., None]].add(b)[..., :m.N].reshape(-1, m.N)
    return (U @ c["T"]).reshape(2, L, 4, m.M), (U @ c["Bt"]).reshape(2, L, 4, m.M)

def move(m, p, get, a, b, xa, xb, cs):
    """Sites a, b take the states xa, xb; cs: the sites whose fields change, padded with L. get(name, rows): rows of a kept matrix."""
    L, N, M = m.L, m.N, m.M; s = get("s", None); idx = get("idx", None); D, X = get("D", None), get("X", None); G0 = get("G", None); C = cs.shape[0]
    s1 = s.at[a].set(xa).at[b].set(xb); on = cs < L; j = jnp.where(on, cs, 0); sp = jnp.arange(2)
    D1, X1 = fields(m, p, s1, j); d0, x0 = D[:, j], X[:, j]
    # Jastrow
    K = jnp.arange(p["nb"].shape[1]); tl = lambda y: jnp.where(on, p["t"][j[:, None], K[None], y[j][:, None], y[p["nb"][j]]].sum(-1), 0.).sum(); dj = tl(s1) - tl(s) + p["t0"][a, xa] - p["t0"][a, s[a]] + p["t0"][b, xb] - p["t0"][b, s[b]]
    da = [f[xa] - f[s[a]] for f in (_q, _z, _p)]; db = [f[xb] - f[s[b]] for f in (_q, _z, _p)]
    for W, f, u, v in zip(("w", "u", "v"), ("fq", "fs", "fp"), da, db):
        F = get(f, None); W = p[W]; dj = dj + u * F[a] + v * F[b] + .5 * (u * u * W[a, a] + v * v * W[b, b]) + u * v * W[a, b]
    # electrons whose row changes: two places per spin (moved: the first only; else the electrons at a and b whose own site changes class)
    oa, ob, na, nb = (s[a] >> sp) & 1, (s[b] >> sp) & 1, (xa >> sp) & 1, (xb >> sp) & 1; mv = oa != na; ca, cb = (s[a] == 3) != (xa == 3), (s[b] == 3) != (xb == 3)
    old = jnp.stack([jnp.where(mv, jnp.where(oa == 1, a, b), a), jnp.full(2, b)], 1); new = jnp.stack([jnp.where(mv, jnp.where(oa == 1, b, a), a), jnp.full(2, b)], 1); live = jnp.stack([mv | ((oa == 1) & ca), ~mv & (ob == 1) & cb], 1)
    old, new = (old + sp[:, None] * L).ravel(), (new + sp[:, None] * L).ravel(); live = live.ravel(); rk = jnp.where(live, idx[old], N)
    # columns: coefficients of the kept sums, for (site c, orbital spin o, spin of the row t, new or old state)
    k0, k1 = s[j], s1[j]; w = jnp.stack([jnp.stack([D1, -d0], -1), jnp.stack([D1 * X1, -d0 * x0], -1)], 0) * on[None, None, :, None]        # (same or mixed, t, c, new/old)
    cf = jnp.stack([jnp.stack([w[0, 0], w[1, 1]]), jnp.stack([w[1, 0], w[0, 1]])])                                                     # (o, t, c, new/old)
    # rows of the moved electrons are left out of the columns: their full new row is in rho
    r = rk; ro = old; st_, si_ = ro // L, ro % L; hit = p["nbB"][si_][:, :, None] == j[None, None]; bb = jnp.where(hit[..., None] & on[None, None, :, None] & live[:, None, None, None], p["B"][st_, si_, :, (s[si_] == 3).astype(int)][:, :, None, :], 0.).sum(1)  # (4, c, state of j)
    bk = jnp.stack([jnp.take_along_axis(bb, k1[None, :, None], 2)[..., 0], jnp.take_along_axis(bb, k0[None, :, None], 2)[..., 0]], -1); Ur = -jnp.einsum("oqcx,qcx->ocq", cf[:, st_], bk)                                                             # (o, c, 4)
    U = get("U", (j, jnp.stack([k1, k0], 1), cf))       # one chain: the coefficients over all rows, then one product per matrix
    if U is not None: U = U.at[:, :, r].add(Ur * live)[..., :N].reshape(2 * C, N)
    def cols(name):
        if U is not None: return jnp.concatenate([U @ get(name, None), get(name, r) * live[:, None]])
        A = get("A" + name, (j, jnp.stack([k1, k0], 1))); rows = get(name, r) * live[:, None]                                  # A: (2, c, 2, M)
        return jnp.concatenate([(jnp.einsum("otcx,tcxm->ocm", cf, A) + jnp.einsum("ocq,qm->ocm", Ur, rows)).reshape(2 * C, M), rows])
    E0, E1 = cols("T"), cols("Bt")
    # new rows as vectors over orbitals
    nt, ni = new // L, new % L; jn = p["nbB"][ni]; q = jn[:, :, None] == j[None, None]; q = q & on[None, None]; isc = q.any(-1); wc = jnp.argmax(q, -1); Dn = jnp.where(isc, D1[nt[:, None], wc], D[nt[:, None], jn]); Xn = jnp.where(isc, X1[nt[:, None], wc], X[nt[:, None], jn])
    rv = p["B"][nt[:, None], ni[:, None], jnp.arange(m.KB)[None], (s1[ni] == 3).astype(int)[:, None], s1[jn]] * Dn * live[:, None]; ri = jnp.concatenate([nt[:, None] * L + jn, (1 - nt)[:, None] * L + jn], 1); rv = jnp.concatenate([rv, rv * Xn], 1)
    Ac = jnp.concatenate([j, L + j]); n = 2 * C + 4
    S = jnp.concatenate([jnp.eye(2 * C, n) + E0[:, Ac].T, (E0[:, ri] * rv[None]).sum(-1).T + jnp.eye(4, n, 2 * C) * ~live[:, None]])
    lu, piv = jax.scipy.linalg.lu_factor(S); det = jnp.prod(jnp.diagonal(lu)) * jnp.where((piv != jnp.arange(n)).sum() % 2, -1., 1.); ratio = det * jnp.exp(dj)
    F = jnp.concatenate([get("Q", Ac), (get("Q", ri) * rv[..., None]).sum(1)]); Vi = jax.scipy.linalg.lu_solve((lu, piv), jnp.eye(n)); Vi = Vi + Vi @ (jnp.eye(n) - S @ Vi); F = Vi @ F
    E1p = E1.reshape(n, 2, L); jj = p["nbS"].T; Fp = F.reshape(n, 2, L); G = jnp.stack([(E1p[:, c][:, jj] * Fp[:, h][:, None]).sum(0) for c in (0, 1) for h in (0, 1)], 1) + G0; cs1 = contract(m, p, G, s1)
    return dict(ratio=ratio, cs=cs1, a=a, b=b, xa=xa, xb=xb, E0=E0, E1=E1, F=F, Vi=Vi, G=G, D1=D1, X1=X1, j=cs, rk=rk, new=new, old=old, live=live, ri=ri, rv=rv, Ac=Ac, da=jnp.stack(da), db=jnp.stack(db))

def values(m, c, f):
    """log|psi| and sign after a move (rows in the kept order)."""
    z = m.c0 + f["cs"]; return c["l"] + jnp.log(jnp.abs(f["ratio"])) + jnp.log(jnp.abs(z)), c["sg"] * jnp.sign(f["ratio"]) * jnp.sign(z)

def accept(m, p, c, f, ok):
    """The kept matrices after a move, or unchanged where ok is false."""
    L, N = m.L, m.N; T = c["T"]; n = f["Vi"].shape[0]; na = n - 4
    Y = jnp.concatenate([T[:, f["Ac"]].T, (T[:, f["ri"]] * f["rv"][None]).sum(-1).T - (jnp.arange(N)[None] == f["rk"][:, None])]); Y = f["Vi"] @ (Y * jnp.concatenate([jnp.ones(na), f["live"].astype(float)])[:, None]) * ok; live = f["live"] & ok; end = lambda i, z: jnp.where(ok, i, z); F = f["F"] * ok
    pt = lambda x, y: x.at[end(f["j"], L)].set(y, mode="drop")
    return dict(s=c["s"].at[end(f["a"], L)].set(f["xa"], mode="drop").at[end(f["b"], L)].set(f["xb"], mode="drop"), T=T + (-Y).T @ f["E0"], Bt=c["Bt"] + (-Y).T @ f["E1"], Q=c["Q"] + f["E0"].T @ (-F), G=jnp.where(ok, f["G"], c["G"]), D=jax.vmap(pt)(c["D"], f["D1"]), X=jax.vmap(pt)(c["X"], f["X1"]),
                idx=c["idx"].at[jnp.where(live, f["old"], m.M)].set(N, mode="drop").at[jnp.where(live, f["new"], m.M)].set(f["rk"], mode="drop"), l=jnp.where(ok, c["l"] + jnp.log(jnp.abs(f["ratio"])), c["l"]), sg=jnp.where(ok, c["sg"] * jnp.sign(f["ratio"]), c["sg"]), cs=jnp.where(ok, f["cs"], c["cs"]),
                **{k: c[k] + ok * (f["da"][i] * p[W][f["a"]] + f["db"][i] * p[W][f["b"]]) for i, (k, W) in enumerate((("fq", "w"), ("fs", "u"), ("fp", "v")))})

def _own(m, p, c):
    """Rows of one chain's kept matrices, or U: coefficients of the changed columns over the rows."""
    s, idx, L = c["s"], c["idx"], m.L
    def get(name, r):
        if r is None: return c[name]
        if name == "U":
            j, x, cf = r; C = j.shape[0]; t = jnp.arange(2)[:, None, None]; i = p["rBi"][j][None]; k = idx[t * L + i]; b = p["B"][t, i, p["rBd"][j][None], (s[i] == 3).astype(int)]      # (2, c, KB, 4)
            b = jnp.take_along_axis(b, jnp.broadcast_to(x[None, :, None], b.shape[:3] + (2,)), 3); v = jnp.einsum("otcx,tckx->otck", cf, b)
            return jnp.zeros((2, C, m.N + 1)).at[jnp.arange(2)[:, None, None, None], jnp.arange(C)[None, None, :, None], k[None]].add(v)
        return c[name][jnp.minimum(r, c[name].shape[0] - 1)]
    return get

def _parent(m, c, A, e):
    """Rows of the kept matrices of parent e, with the per-site sums made once per parent."""
    def get(name, r):
        if r is None: return c[name][e]
        if name == "U": return None
        if name in ("AT", "ABt"): j, x = r; return A[name][e][jnp.arange(2)[:, None, None], j[None, :, None], x[None]]
        return c[name][e, jnp.minimum(r, c[name].shape[1] - 1)]
    return get

def parity(idx, N, L):
    """Sign that takes the kept row order to the order of (spin, site)."""
    at = jnp.argsort(idx)[:N]; return jnp.where((jnp.triu(at[:, None] > at[None], 1)).sum() % 2, -1., 1.)      # at[row] = orbital

class Host:
    PAR, ROW, LONE = 16, 1024, 8
    def __init__(self, d, slots=512, every=400):
        self.m = m = Model(d); self.every = every; self.L = m.L; self.ch = {}; self.slots = slots; p = m.p; self.count = dict(fresh=0, chain=0, near=0, redo=0)
        axf = jax.vmap(functools.partial(fresh, m), (None, 0)); self.fresh = jax.jit(axf)
        self.lone = jax.jit(lambda p, s: (lambda c: (c["l"] + jnp.log(jnp.abs(m.c0 + c["cs"])), c["sg"] * jnp.sign(m.c0 + c["cs"])))(axf(p, s)))
        prop1 = lambda p, c, mv: move(m, p, _own(m, p, c), *mv); prop = jax.vmap(prop1, (None, 0, 0)); acc = jax.vmap(functools.partial(accept, m), (None, 0, 0, 0))
        def sel(k, x, y): return jax.tree_util.tree_map(lambda u, v: jnp.where(k.reshape(k.shape + (1,) * (u.ndim - 1)), u, v), x, y)
        def val(p, c, f): l, sg = jax.vmap(functools.partial(values, m))(c, f); return l, sg * jax.vmap(lambda i: parity(i, m.N, m.L))(c["idx"])
        def step(p, c, f, ok, mv, fresh_mv):     # first take over the moves that the chains have made, then look at the new ones
            c = acc(p, c, f, ok); g = prop(p, c, mv); f = sel(fresh_mv, g, f); l, sg = val(p, c, g); z = m.c0 + c["cs"]; return c, f, l, sg, c["l"] + jnp.log(jnp.abs(z)), c["sg"] * jnp.sign(z) * jax.vmap(lambda i: parity(i, m.N, m.L))(c["idx"])
        def look(p, c, f, mv, k): return sel(k, prop(p, c, mv), f)
        self.first = jax.jit(prop); self.step = jax.jit(step, donate_argnums=(1, 2)); self.look = jax.jit(look, donate_argnums=(2,))
        def many(p, s):
            c = axf(p, s); A, B = jax.vmap(functools.partial(sums, m), (None, 0))(p, c); return c, dict(AT=A, ABt=B), c["l"] + jnp.log(jnp.abs(m.c0 + c["cs"])), c["sg"] * jnp.sign(m.c0 + c["cs"])
        def near(p, c, A, e, mv):
            def one(e, mv): f = move(m, p, _parent(m, c, A, e), *mv); z = m.c0 + f["cs"]; return c["l"][e] + jnp.log(jnp.abs(f["ratio"])) + jnp.log(jnp.abs(z)), c["sg"][e] * jnp.sign(f["ratio"]) * jnp.sign(z)
            return jax.vmap(one)(e, mv)
        self.many = jax.jit(many); self.near = jax.jit(near)
    # ---- numpy side
    def moves(self, s, y, C):
        """The two sites in which rows of y differ from rows of s (equal rows: two sites with their own states)."""
        df = s != y; n = len(s); a = df.argmax(1); b = self.L - 1 - df[:, ::-1].argmax(1); same = ~df.any(1); a[same] = 0; b[same] = 1; r = np.arange(n); cs = self.m.csites(a, b, 8) if C == 8 else None; cs = self.m.csites(a, b, 10) if cs is None else cs
        k = 0      # electrons between the two sites, for every spin that moved: the order of the rows is by site
        x = s[r, a] ^ y[r, a]; cum = [np.cumsum((y >> t) & 1, 1) for t in (0, 1)]
        for t in (0, 1): k = k + ((x >> t) & 1) * (cum[t][r, b] - ((y[r, b] >> t) & 1) - cum[t][r, a])
        mv = (a.astype(np.int32), b.astype(np.int32), y[r, a].astype(np.int32), y[r, b].astype(np.int32), cs.astype(np.int32)); return mv, np.where(k & 1, -1., 1.), same
    def chains(self, S):
        n = len(S); st = self.ch.get(n); p = self.m.p; I = S.astype(np.int32)
        if st is None or st["age"] >= self.every: return self._start(n, S)
        cur, la, lb = st["s"], st["la"], st["lb"]; far = lambda a: (a != S).sum(1) > 2; f0 = far(cur); take = np.zeros(n, bool)
        if f0.any():
            t1 = f0 & st["ha"] & ~far(la); t2 = f0 & ~t1 & st["hb"] & ~far(lb)
            if (f0 & ~t1 & ~t2).any(): return self._start(n, S)
            need = (t1 & ~st["fa"]) | t2      # the move made is not the one last worked out
            if need.any():
                q = np.where(t2[:, None], lb, la); q = np.where(need[:, None], q, cur); mv, _, _ = self.moves(cur, q, 10)
                st["f"] = self.look(p, st["c"], st["f"], mv, need); self.count["redo"] += 1
            take = f0; cur = np.where(take[:, None], np.where(t2[:, None], lb, la), cur); st["s"] = cur; st["age"] += 1
            for k in ("ha", "hb", "fa"): st[k] = st[k] & ~take
        mv, hs, same = self.moves(cur, S, 10)      # the sampler also exchanges sites far apart
        st["c"], st["f"], l, sg, l0, s0 = self.step(p, st["c"], st["f"], take, mv, ~same); l, sg, l0, s0 = map(np.asarray, (l, sg, l0, s0)); self.count["chain"] += n
        k = ~same; st["lb"] = np.where(k[:, None], st["la"], st["lb"]); st["hb"] = np.where(k, st["ha"], st["hb"]); st["la"] = np.where(k[:, None], S, st["la"]); st["ha"] = st["ha"] | k; st["fa"] = st["fa"] | k
        l, sg = np.where(same, l0, l), np.where(same, s0, sg * hs); bad = np.nonzero(~np.isfinite(l))[0]
        if len(bad): l, sg = l.copy(), sg.copy(); l[bad], sg[bad] = self.alone(S[bad]); st["fa"][bad] = False      # a move onto a node, or a chain that starts on one
        return l, sg
    def _start(self, n, S):
        c = self.fresh(self.m.p, S.astype(np.int32)); mv, _, _ = self.moves(S, S, 10); self.count["fresh"] += n
        self.ch = {n: dict(c=c, f=self.first(self.m.p, c, mv), s=S.copy(), la=S.copy(), lb=S.copy(), ha=np.zeros(n, bool), hb=np.zeros(n, bool), fa=np.zeros(n, bool), age=0)}
        z = self.m.c0 + np.asarray(c["cs"]); l = np.asarray(c["l"]) + np.log(np.abs(z)); return np.where(np.isfinite(l), l, -np.inf), np.where(np.isfinite(l), np.asarray(c["sg"]) * np.sign(z), 1.)
    def alone(self, S):
        """From scratch, for rows with no neighbour in the batch."""
        out = np.empty((2, len(S)))
        for z in range(0, len(S), self.LONE):
            q = S[z:z + self.LONE]; k = len(q); l, sg = self.lone(self.m.p, np.concatenate([q, np.repeat(q[:1], self.LONE - k, 0)]).astype(np.int32)); out[:, z:z + k] = np.asarray(l)[:k], np.asarray(sg)[:k]
        self.count["fresh"] += len(S); bad = ~np.isfinite(out[0]); out[0, bad], out[1, bad] = -np.inf, 1.; return out
    def parents(self, S):
        """Blocks of rows that each differ from a common configuration in at most two sites: [(first, last + 1, parent)], and the rows on their own."""
        n, r, out, lone = len(S), 0, [], []
        while r < n:
            par = None
            for u, v in ((7, 17), (5, 11), (3, 7), (1, 2)):
                if r + v < n:
                    a, b, d = S[r], S[r + u], S[r + v]; q = np.where((a == b) | (a == d), a, b)
                    if max((q != a).sum(), (q != b).sum(), (q != d).sum()) <= 2 and all(((q >> t) & 1).sum() == ((a >> t) & 1).sum() for t in (0, 1)): par = q; break
            if par is None: lone.append(r); r += 1; continue
            e = r
            while e < n:
                w = (S[e:e + 1024] != par).sum(1) > 2; e += int(w.argmax()) if w.any() else len(w)
                if w.any(): break
            out.append((r, e, par)); r = e
        return out, np.array(lone, int)
    def connected(self, S):
        out = np.empty((2, len(S))); blocks, lone = self.parents(S); p = self.m.p
        if len(lone): out[:, lone] = self.alone(S[lone])
        for z in range(0, len(blocks), self.PAR):
            bl = blocks[z:z + self.PAR]; P = np.stack([x[2] for x in bl]); np_ = next(k for k in (1, 2, 4, 8, 16) if k >= len(P)); P = np.concatenate([P, np.repeat(P[:1], np_ - len(P), 0)]); c, A, l0, s0 = self.many(p, P.astype(np.int32)); l0, s0 = np.asarray(l0), np.asarray(s0); self.count["fresh"] += len(bl)
            row = np.concatenate([np.arange(x[0], x[1]) for x in bl]); e = np.concatenate([np.full(x[1] - x[0], i) for i, x in enumerate(bl)]); got = []
            own = np.concatenate([(S[x[0]:x[1]] == x[2]).all(1) for x in bl]); out[0, row[own]], out[1, row[own]] = l0[e[own]], s0[e[own]]; row, e = row[~own], e[~own]      # the configuration itself, also used as padding
            for y in range(0, len(row), self.ROW):
                r, f = row[y:y + self.ROW], e[y:y + self.ROW]; mv, hs, _ = self.moves(P[f], S[r], 8); k = self.ROW - len(r); pad = lambda x: np.concatenate([x, np.repeat(x[:1], k, 0)]) if k else x
                got.append((r, hs, self.near(p, c, A, pad(f), tuple(map(pad, mv)))))
            for r, hs, (l, sg) in got: l, sg = np.asarray(l)[:len(r)], np.asarray(sg)[:len(r)]; out[0, r], out[1, r] = l, sg * hs
            self.count["near"] += len(row)
        bad = np.nonzero(~np.isfinite(out[0]))[0]
        if len(bad): out[:, bad] = self.alone(S[bad])
        return out
    def __call__(self, x):
        x = np.asarray(x, np.int8).reshape(-1, 2 * self.L); S = x[:, self.L:] + 2 * x[:, :self.L]; n = len(S); d = lambda a, b: (S[a] != S[b]).sum()
        l, sg = self.chains(S) if n <= self.slots and not (n > 2 and d(0, 1) <= 4 and d(1, 2) <= 4) else self.connected(S)
        return l + 1j * np.where(sg < 0, np.pi, 0.)

def build(params_path):
    return Host({k: v for k, v in np.load(params_path).items()})
