"""States of whole cells against the certificates (own code; from the author only sites, weights, overlaps, X, T, mu and one L).
A cell is Z^2 modulo two period vectors, each with a sign +1 / -1 for electrons.  A state is a real vector over configurations (any state: ground states, random, no symmetry).
For every translation and point operation g the operators c_x of the cluster are s_g(x) c_(g x) of the cell; the marginal in that frame comes from
reordering creation operators (signs) and summing over the rest.  Checked: tr K rho = E / V, S(A+c) - S(A) + S(iA+c) - S(iA) >= 0 for every single g, S(c|A) >= 0 in the mean
(also after averaging over spin rotations), and tr K rho - mu n - T S(c|A) >= value."""
import itertools, math, sys, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import refeval as r

OPS = [((a, 0), (0, b)) for a in (1, -1) for b in (1, -1)] + [((0, a), (b, 0)) for a in (1, -1) for b in (1, -1)]


class Cell:
    def __init__(s, T1, T2, s1=1, s2=1):
        s.T, s.s, s.det = (T1, T2), (s1, s2), T1[0] * T2[1] - T1[1] * T2[0]
        R = range(-abs(T1[0]) - abs(T2[0]) - 1, abs(T1[0]) + abs(T2[0]) + 2); Q = range(-abs(T1[1]) - abs(T2[1]) - 1, abs(T1[1]) + abs(T2[1]) + 2)
        s.sites = sorted({s.wrap((x, y))[0] for x in R for y in Q}); s.at = {p: i for i, p in enumerate(s.sites)}; s.V = len(s.sites); assert s.V == abs(s.det)

    def wrap(s, p):
        (a, b), (c, d) = s.T; m = (p[0] * d - p[1] * c) // s.det; n = (a * p[1] - b * p[0]) // s.det
        return (p[0] - m * a - n * c, p[1] - m * b - n * d), (s.s[0] ** (m % 2)) * (s.s[1] ** (n % 2))

    def site(s, p): q, g = s.wrap(p); return s.at[q], g

    def bonds(s, vecs): return [(i, *s.site((p[0] + dx, p[1] + dy))) for i, p in enumerate(s.sites) for dx, dy in vecs]


class Space:
    """Configurations of V sites with u up and d down electrons (b = 3: no double occupancy), any V, found by random hashes."""
    def __init__(s, V, b, u, d):
        s.V, s.b, s.u, s.d = V, b, u, d; rows = []
        up = np.array(list(itertools.combinations(range(V), u)), np.int16).reshape(math.comb(V, u), u)
        if b == 4:
            dn = np.array(list(itertools.combinations(range(V), d)), np.int16).reshape(math.comb(V, d), d)
            D = np.zeros((len(up), len(dn), V), np.int8)
            D[np.arange(len(up))[:, None, None], np.arange(len(dn))[None, :, None], up[:, None, :]] += 1
            D2 = np.zeros((len(dn), V), np.int8); D2[np.arange(len(dn))[:, None], dn] = 2; s.D = (D + D2[None]).reshape(-1, V)
        else:
            free = np.array(list(itertools.combinations(range(V - u), d)), np.int16).reshape(math.comb(V - u, d), d)
            m = np.ones((len(up), V), bool); m[np.arange(len(up))[:, None], up] = False
            rest = np.nonzero(m)[1].reshape(len(up), V - u).astype(np.int16)
            D = np.zeros((len(up) * len(free), V), np.int8); k = np.repeat(np.arange(len(up)), len(free)); D[np.arange(len(D))[:, None], up[k]] = 1
            D[np.arange(len(D))[:, None], rest[k[:, None], np.tile(free, (len(up), 1))]] = 2; s.D = D
        s.h = np.random.default_rng(1).integers(0, 2 ** 63, (V, 4), dtype=np.uint64) * np.uint64(2) + np.uint64(1); s.h[:, 0] = 0
        key = s.keys(s.D); s.order = np.argsort(key); s.sorted = key[s.order]; assert (np.diff(s.sorted) > 0).all(); s.b = b

    def keys(s, D): return s.h[np.arange(s.V)[None], D].sum(1)
    def find(s, D):
        k = s.keys(D); i = np.searchsorted(s.sorted, k); assert (s.sorted[np.minimum(i, len(s.sorted) - 1)] == k).all(); return s.order[i]


def hamiltonian(cell, sp_, model):
    kind, *par = model; o = []; nn = ((1, 0), (0, 1)); nnn = ((1, 1), (1, -1))
    for i, j, g in cell.bonds(nn): o += r.hopping(i, j, 1. * g) + (r.exchange(i, j, par[0]) if kind == "tj" else [])
    if kind == "hubbard":
        if par[1]:
            for i, j, g in cell.bonds(nnn): o += r.hopping(i, j, par[1] * g)
        o += [(par[0], r.number(i, 0) + r.number(i, 1)) for i in range(cell.V)]
    return r.matrix(sp_, o)


def marginal(space, psi, pos, sgn, cums):
    """Matrix over all digits of the sites pos (first digit fastest) in the frame C_x = sgn_x c_(pos x); cums: number of odd sites before each site."""
    D = space.D; k = len(pos); odd, before = cums; s = np.zeros(len(D), np.int64); key = np.zeros(len(D), np.int64)
    rest = space.full.copy() if hasattr(space, "full") else space.keys(D); space.full = space.keys(D) if not hasattr(space, "full") else space.full
    for a, p in enumerate(pos):
        c = before[:, p].astype(np.int64)
        for q in pos[:a]:
            if q < p: c = c - odd[:, q]
        s += odd[:, p] * c + (odd[:, p] if sgn[a] < 0 else 0)
        key += D[:, p].astype(np.int64) * space.b ** a; rest -= space.h[p, D[:, p]]
    v = psi * (1 - 2 * (s % 2)); _, lab = np.unique(rest, return_inverse=True)
    A = sp.csr_matrix((v, (key, lab.ravel())), (space.b ** k, lab.max() + 1)); return A @ A.T


def entropy(m):
    """Entropy of a sparse or dense density matrix."""
    keep = np.nonzero(m.diagonal() > 1e-15)[0]; m = m.tocsr()[keep][:, keep].toarray() if sp.issparse(m) else m[np.ix_(keep, keep)]; w = np.linalg.eigvalsh(m); w = w[w > 1e-15]; return float(-(w * np.log(w)).sum())


def last_out(m, b, k):
    m = m.tocoo(); f = b ** (k - 1); ok = m.row // f == m.col // f; return sp.coo_matrix((m.data[ok], (m.row[ok] % f, m.col[ok] % f)), (f, f)).tocsr()


def invariant(m, n, b):
    """Average over spin rotations: one matrix per (N, 2S), normalised with sum (2S+1) tr = 1; m is the matrix over all digits."""
    out = {}
    for q, lv in STATES(n, b).items():
        x = 0.
        for M, B in lv.items(): cf = r.Conf(n, b, (q[0] + M) // 2, (q[0] - M) // 2); x = x + B @ (m[cf.key][:, cf.key].toarray()) @ B.T
        out[q] = x / (q[1] + 1)
    return out
_st = {}
def STATES(n, b):
    if (n, b) not in _st: _st[n, b] = r.states(n, b)
    return _st[n, b]
def entropy_inv(bl): return sum((q[1] + 1) * -sum(w * math.log(w) for w in np.linalg.eigvalsh(x) if w > 1e-15) for q, x in bl.items())


def fits(P, cell):
    S = [p for p in P] + [(-x, -y) for x, y in P[:-1]]
    return all(len({cell.site((O[0][0] * x + O[0][1] * y, O[1][0] * x + O[1][1] * y))[0] for x, y in S}) == len(S) for O in OPS)


def run(name, cell, u, d, psis, L=None, prob=None, single=True, scramble=None, label="", spin=True):
    """All checks for the certificate NAME; psis: function (space, H) -> list of (label, vector or list of degenerate vectors)."""
    c = r.read(name); P, b, n = c["P"], c["b"], len(c["P"]); kind, *par = c["model"]; model = (kind, *[float(r.Fr(x)) for x in par]); t0 = time.time()
    space = Space(cell.V, b, u, d); H = hamiltonian(cell, space, model); ok = fits(P, cell); ix = {p: i for i, p in enumerate(P)}
    odd = ((r.UPS[space.D] + r.DNS[space.D]) % 2).astype(np.int64); cums = odd, np.cumsum(odd, 1) - odd
    parts = [(r.Part(X, len(R), b), [ix[p] for p in R], [ix[p] for p in Q]) for X, (R, Q) in zip(c["X"], c["overlaps"])]; r.Part.store.clear()
    if scramble: parts = [(X, R, scramble(Q)) for X, R, Q in parts]
    terms = r.energy_terms(c); res = []
    for lab, vecs in psis(space, H):
        vecs = vecs if isinstance(vecs, list) else [vecs]; E = np.mean([v @ (H @ v) for v in vecs]) / cell.V; rho = 0.; low = np.inf; cnt = 0; mean = 0.
        for O in OPS:
            for t in cell.sites:
                fr = [cell.site((O[0][0] * x + O[0][1] * y + t[0], O[1][0] * x + O[1][1] * y + t[1])) for x, y in P]; m = 0.
                for v in vecs: m = m + marginal(space, v, [f[0] for f in fr], [f[1] for f in fr], cums) / len(vecs)
                rho = rho + m; cnt += 1
                if single:
                    fi = [cell.site((-O[0][0] * x - O[0][1] * y + t[0], -O[1][0] * x - O[1][1] * y + t[1])) for x, y in P]; mi = 0.
                    for v in vecs: mi = mi + marginal(space, v, [f[0] for f in fi], [f[1] for f in fi], cums) / len(vecs)
                    g = entropy(m) - entropy(last_out(m, b, n)); gi = entropy(mi) - entropy(last_out(mi, b, n)); low = min(low, g + gi); mean += g / (8 * cell.V)
        rho = sp.csr_matrix(rho / cnt); tr = 0.; e1 = 0.; e2 = 0.
        for q in r.path_list(n, b):
            for M in range(-q[1], q[1] + 1, 2):
                if q[1] != q[0] and q[1] != 2 * n - q[0] and False: continue
        for uu in range(min(u, n) + 1):
            for dd in range(min(d, n) + 1):
                if b == 3 and uu + dd > n: continue
                cf = r.Conf(n, b, uu, dd)
                if not len(cf.D): continue
                x = rho[cf.key][:, cf.key].toarray(); w = np.trace(x)
                if w < 1e-15: continue
                tr += w; e1 += float((r.matrix(cf, terms).multiply(x.T)).sum()); keep = np.eye(len(cf.D))
                for X, R, Q in parts: W = np.zeros_like(keep); X.apply(keep, cf, R, W, 1.); X.apply(keep, cf, Q, W, -1.); e2 += float((W * x.T).sum())
        S0 = entropy(rho) - entropy(last_out(rho, b, n)); S = entropy_inv(invariant(rho, n, b)) - entropy_inv(invariant(last_out(rho, b, n), n - 1, b)) if spin else np.nan; dens = (u + d) / cell.V
        F = e1 + e2 - c["mu"] * dens - c["T"] * S; v = prob.floor(L) if prob else np.nan
        print(f"{name} {label} {'fits' if ok else 'DOES NOT FIT'} N={u}+{d} {lab}: E/V {E:.10f}  tr K rho - E/V {e1 + e2 - E:+.1e} (X terms {e2:+.1e})  tr rho {tr:.9f}  least single sum {low:.4f}  S(c|A) {S0:.5f}, spin averaged {S:.5f}  "
              f"tr K rho - mu n - T S = {F:.6f} >= {v:.6f}: {'ok' if not F < v else 'VIOLATED'}   floor {v + c['mu'] * dens:.6f}   ({time.time() - t0:.0f} s)", flush=True)
        res.append((E, e1 + e2 - E, low, S0, S, F, v))
    return res


def ground(k=6, tol=1e-9):
    def f(space, H):
        if H.shape[0] < 400: w, v = np.linalg.eigh(H.toarray())
        else: w, v = sla.eigsh(H, k=k, which="SA", tol=tol); o = np.argsort(w); w, v = w[o], v[:, o]
        g = [v[:, i] for i in range(len(w)) if w[i] < w[0] + 1e-7]
        return [(f"ground state ({len(g)}-fold here), mixture", g), ("one ground state", g[0]), ("higher state", v[:, min(len(g), len(w) - 1)])]
    return f


def random_states(count, seed=0):
    g = np.random.default_rng(seed)
    def f(space, H):
        o = []
        for a in range(count):
            v = g.normal(size=H.shape[0]) * np.exp(g.normal(size=H.shape[0]) * a); o.append((f"random state {a}", v / np.linalg.norm(v)))
        return o
    return f
