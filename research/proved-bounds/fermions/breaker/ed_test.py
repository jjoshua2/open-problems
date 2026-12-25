"""Referee's direct test on small REAL cells: both sides of the certificate identity in exactly diagonalised, correlated states.

State: uniform mixture of a full eigenspace of H(U', t'), completed to full spin multiplets, so it is translation and SU(2) invariant and real.
For each certificate (its own U, t', density n0):
   <H>/V  =?  const + lam0 (n - n0) + sum_blocks [ sum_ijr Z_ij(r) <(O_i - m_i)' T_r (O_j - m_j)> ] + alpha + 2 beta.<O - m> + sum_X lam_X <[H, mean of the 8 images of X]>
Products are formed on the cell itself by acting with c, c' on Fock states (Jordan-Wigner), T_r O_j is taken with the antiperiodic sign. No expansion table is used."""
import sys, pickle, itertools, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
sys.path.insert(0, "/tmp/brk_c")
UP, DN = 0, 1

class Cell:
    def __init__(self, Lx, Ly, anti):
        self.Lx, self.Ly, self.anti, self.V = Lx, Ly, anti, Lx * Ly
    def mode(self, x, y, s):
        w = y // self.Ly
        return (x % self.Lx) * self.Ly + y % self.Ly + self.V * s, -1.0 if self.anti and w % 2 else 1.0
    def codes(self, nu, nd):
        half = lambda k: np.array([sum(1 << i for i in c) for c in itertools.combinations(range(self.V), k)] if 0 <= k <= self.V else [], dtype=np.int64)
        a, b = half(nu), half(nd)
        return np.sort((a[None, :] | (b[:, None] << self.V)).ravel())
    def act(self, word, codes, amp):
        """word applied to a state: codes and amplitudes of the result (without collecting)."""
        c, v = codes, amp
        for x, y, s, d in reversed(word):
            m, f = self.mode(x, y, s)
            bit = np.int64(1) << np.int64(m)
            ok = ((c & bit) != 0) != bool(d)
            c, v = c[ok], v[ok]
            v = v * f * (1 - 2.0 * (np.bitwise_count(c & (bit - 1)) & 1))
            c = c ^ bit
        return c, v

def H_words(cell, tp, U):
    out = []
    for x in range(cell.Lx):
        for y in range(cell.Ly):
            for dx, dy, t in ((1, 0, 1.0), (0, 1, 1.0), (1, 1, tp), (1, -1, tp)):
                if t:
                    for s in (UP, DN):
                        a, b = (x, y), (x + dx, y + dy)
                        out += [(-t, [(*a, s, 1), (*b, s, 0)]), (-t, [(*b, s, 1), (*a, s, 0)])]
            out.append((U, [(x, y, UP, 1), (x, y, UP, 0), (x, y, DN, 1), (x, y, DN, 0)]))
    return out

def apply_poly(cell, p, codes, amp, target):
    """Dense vector on the sorted list `target`."""
    r = np.zeros(len(target))
    for a, w in p:
        c, v = cell.act(w, codes, amp)
        if len(c):
            i = np.searchsorted(target, c)
            assert (target[np.minimum(i, len(target) - 1)] == c).all()
            r += a * np.bincount(i, v, minlength=len(target))
    return r

def matrix(cell, p, codes):
    n = len(codes); rows, cols, vals = [], [], []
    for a, w in p:
        idx = np.arange(n)
        c, v = codes, np.ones(n)
        for x, y, s, d in reversed(w):
            m, f = cell.mode(x, y, s)
            bit = np.int64(1) << np.int64(m)
            ok = ((c & bit) != 0) != bool(d)
            c, v, idx = c[ok], v[ok], idx[ok]
            v = v * f * (1 - 2.0 * (np.bitwise_count(c & (bit - 1)) & 1)); c = c ^ bit
        rows.append(np.searchsorted(codes, c)); cols.append(idx); vals.append(a * v)
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))

def lowest(cell, nu, nd, tp, U, k=10, which=0):
    codes = cell.codes(nu, nd)
    H = matrix(cell, H_words(cell, tp, U), codes)
    assert abs(H - H.T).max() < 1e-12
    if len(codes) < 3000: e, v = np.linalg.eigh(H.toarray())
    else:
        e, v = sla.eigsh(H, k=k, which="SA", tol=1e-13); o = np.argsort(e); e, v = e[o], v[:, o]
    levels = [0] + [i for i in range(1, len(e)) if e[i] - e[i - 1] > 1e-7]
    a = levels[which]; b = (levels + [len(e)])[which + 1]
    assert len(codes) < 3000 or b < len(e), "eigenspace not closed: raise k"
    return codes, e[a], np.linalg.qr(v[:, a:b])[0]

def multiplets(cell, nu, nd, codes, vecs):
    """[(weight, (nu, nd), codes, vector)]: every spin component of the eigenspace, uniformly weighted."""
    V = cell.V
    lower = lambda x, y: [(1.0, [(x, y, DN, 1), (x, y, UP, 0)])]
    raise_ = lambda x, y: [(1.0, [(x, y, UP, 1), (x, y, DN, 0)])]
    Sm = [t for x in range(cell.Lx) for y in range(cell.Ly) for t in lower(x, y)]
    Sp = [t for x in range(cell.Lx) for y in range(cell.Ly) for t in raise_(x, y)]
    if nu < nd: raise ValueError
    # S^2 = S- S+ + m(m+1)
    up = cell.codes(nu + 1, nd - 1) if nd else None
    m = (nu - nd) / 2
    if nd:
        W = np.array([apply_poly(cell, Sp, codes, vecs[:, i], up) for i in range(vecs.shape[1])]).T
        S2 = W.T @ W + m * (m + 1) * np.eye(vecs.shape[1])
    else: S2 = m * (m + 1) * np.eye(vecs.shape[1])
    w, u = np.linalg.eigh(S2)
    out, spins = [], []
    n = vecs.shape[1]
    for i in range(n):
        S = (np.sqrt(1 + 4 * w[i]) - 1) / 2
        assert abs(2 * S - round(2 * S)) < 1e-6, w
        S = round(2 * S) / 2; spins.append(S)
        v0 = vecs @ u[:, i]
        weight = 1 / (n * (2 * S + 1))
        out.append((weight, (nu, nd), codes, v0))
        for op, step in ((Sm, -1), (Sp, 1)):
            c, v, a, b = codes, v0, nu, nd
            while abs((a - b) / 2 + step) <= S:
                a, b = a + step, b - step
                t = cell.codes(a, b)
                v = apply_poly(cell, op, c, v, t); v /= np.linalg.norm(v); c = t
                out.append((weight, (a, b), c, v))
    assert abs(sum(o[0] for o in out) - 1) < 1e-12
    return out, spins

def shift(p, r): return [(a, [(x + r[0], y + r[1], s, d) for x, y, s, d in u]) for a, u in p]
PT = ((1,0,0,1),(-1,0,0,1),(1,0,0,-1),(-1,0,0,-1),(0,1,1,0),(0,-1,1,0),(0,1,-1,0),(0,-1,-1,0))
def image(p, g): return [(a, [(g[0]*x + g[1]*y, g[2]*x + g[3]*y, s, d) for x, y, s, d in u]) for a, u in p]

def mean(cell, state, p):
    """Mean of a polynomial that keeps (nu, nd)."""
    return sum(w * (v @ apply_poly(cell, p, c, v, c)) for w, _, c, v in state)

def run(Lx, Ly, anti, nu, nd, tp0, U0, certs, which=0, k=10):
    t0 = time.time()
    cell = Cell(Lx, Ly, anti)
    codes, e, vecs = lowest(cell, nu, nd, tp0, U0, k=k, which=which)
    state, spins = multiplets(cell, nu, nd, codes, vecs)
    n = (nu + nd) / cell.V
    print(f"cell {Lx}x{Ly} {'PA' if anti else 'P'} {nu}+{nd} state: level {which} of H(U={U0}, t'={tp0}), E/V {e/cell.V:.9f}, degeneracy {vecs.shape[1]}, spins {sorted(set(spins))}, components {len(state)}", flush=True)
    G, M = {}, {}
    first = certs[0]
    ref = first["blocks"]
    for ib, b in enumerate(ref):
        d = b["polys"][0][0][1]
        dn = [sum((1 if q else -1) for _, _, s, q in d if s == z) for z in (UP, DN)]
        n_ops = len(b["polys"])
        g = np.zeros((n_ops, n_ops, len(b["shifts"])))
        mm = np.zeros(n_ops)
        fullany = [k for k in range(len(b["shifts"])) if any(c["blocks"][ib]["full"][:, :, k].any() for c in certs)]
        for w, (a, bb), c, v in state:
            na, nb = a + dn[0], bb + dn[1]
            if na < 0 or nb < 0: continue
            target = cell.codes(na, nb)
            A0 = np.array([apply_poly(cell, p, c, v, target) for p in b["polys"]])
            if b["one"]: mm += w * (A0 @ v)
            done = {}
            for kk in fullany:
                r = tuple(int(x) for x in b["shifts"][kk])
                key = (r[0] % Lx, r[1] % Ly)
                sg = -1.0 if anti and b["odd"] and (r[1] // Ly) % 2 else 1.0
                if key not in done:
                    done[key] = A0 @ np.array([apply_poly(cell, shift(p, key), c, v, target) for p in b["polys"]]).T
                g[:, :, kk] += w * sg * done[key]
        G[ib], M[ib] = g, mm
    words = {}
    for c in certs:
        q, lam = c["q"], c["lam"]
        if min(Lx, Ly) < q["odd"][0]: continue
        H = H_words(cell, q["tp"], q["U"])
        energy = mean(cell, state, H) / cell.V
        rhs = c["value"] * 0 + c["const"] + lam[0] * (n - q["density"])
        parts = {}
        for ib, b in enumerate(c["blocks"]):
            m = b["middle"]
            g = G[ib]
            if b["one"]:
                g = g - m[:, None, None] * M[ib][None, :, None] - m[None, :, None] * M[ib][:, None, None] + (m[:, None] * m[None])[:, :, None]
            x = (b["full"] * g).sum()
            if b["one"]: x += b["alpha"] + 2 * b["beta"] @ (M[ib] - m)
            parts[b["name"]] = x; rhs += x
        st = 0.0
        for l, X in zip(lam[1:], c["X"]):
            for gg in PT:
                gX = image(X, gg)
                for w, _, cc, v in state:
                    Hv = sum(a * 0 for a in ()) if False else None
                    # <[H, X]> = <H v| X v> - <v| X H v>
                    hv = HV[id(c), id(v)] if (id(c), id(v)) in HV else HV.setdefault((id(c), id(v)), apply_poly(cell, H, cc, v, cc))
                    st += l / 8 * w * (hv @ apply_poly(cell, gX, cc, v, cc) - v @ apply_poly(cell, gX, cc, hv, cc))
        HV.clear()
        rhs += st
        print(f"   {c['name']:16s} energy {energy:+.10f} certificate side {rhs:+.10f} difference {energy - rhs:+.2e}  (sum of block terms {sum(parts.values()):.4f}, smallest {min(parts.values()):+.1e}, stationarity {st:+.1e}, floor {c['const'] + lam[0] * (n - q['density']):.4f})", flush=True)
    print(f"   time {time.time()-t0:.0f}s", flush=True)
HV = {}

def load(names):
    out = []
    for n in names:
        D = pickle.load(open(f"/tmp/brk_c/{n}.pkl", "rb")); D["name"] = n
        D["const"] = float(D["r"][0])
        out.append(D)
    return out
