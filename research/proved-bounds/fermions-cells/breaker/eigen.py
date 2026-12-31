"""Exact interacting eigenstates on real tori: energy per site - constant - mu (n - n0) = sum_ijr Z_ij(r) <O_i' T_r O_j>, spin averaged.
Operators act on Fock states (no expansion, no tables). In an eigenstate with the certificate's number of electrons every row must vanish.
    python3 eigen.py NAME Lx Ly anti up down [skip: which eigenstate]"""
import sys, os, pickle, itertools, re
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__))
name, Lx, Ly, anti, nu, nd = sys.argv[1], *map(int, sys.argv[2:7])
D = pickle.load(open(f"{HERE}/work/{name}.pkl", "rb")); V = Lx * Ly
U, tp = float(D["q"]["U"]), float(D["q"]["tp"])
class Sector:
    def __init__(s, nu, nd):
        half = lambda k: np.sort(np.array([sum(1 << i for i in c) for c in itertools.combinations(range(V), k)], np.int64)) if 0 <= k <= V else np.zeros(0, np.int64)
        s.u, s.d, s.n = half(nu), half(nd), None; s.n = len(s.u) * len(s.d); s.nu = nu
    def codes(s): return np.repeat(s.u, len(s.d)), np.tile(s.d, len(s.u))
    def find(s, a, b): return np.searchsorted(s.u, a) * len(s.d) + np.searchsorted(s.d, b)
pop = np.bitwise_count
def act(word, a, b, v):
    """the word on Fock states (a up, b down; up modes first)"""
    keep = np.arange(len(a))
    for x, y, s, d in reversed(word):
        w, m = y // Ly, np.int64((x % Lx) * Ly + y % Ly); bit = np.int64(1) << m
        c = b if s else a
        ok = ((c & bit) != 0) != bool(d)
        a, b, v, keep = a[ok], b[ok], v[ok], keep[ok]; c = b if s else a
        odd = pop(c & (bit - 1)) + (pop(a) if s else 0)
        v = v * (1.0 - 2.0 * (odd & 1)) * (-1 if anti and w % 2 else 1)
        if s: b = b ^ bit
        else: a = a ^ bit
    return a, b, v, keep
S = Sector(nu, nd); a0, b0 = S.codes(); one = np.ones(S.n)
def matrix(p):
    M = sp.csr_matrix((S.n, S.n))
    for f, w in p:
        a, b, v, k = act(w, a0, b0, one); M = M + f * sp.csr_matrix((v, (S.find(a, b), k)), shape=(S.n, S.n))
    return M
H = sp.csr_matrix((S.n, S.n))
for x in range(Lx):
    for y in range(Ly):
        for dx, dy, t in ((1, 0, 1.0), (0, 1, 1.0), (1, 1, tp), (1, -1, tp)):
            if t:
                for s in (0, 1):
                    M = matrix([(-t, [(x, y, s, 1), (x + dx, y + dy, s, 0)])]); H = H + M + M.T
        H = H + U * matrix([(1, [(x, y, 0, 1), (x, y, 0, 0), (x, y, 1, 1), (x, y, 1, 0)])])
def translation(dx, dy):
    """T c_x T' = c_{x+d} on Fock states, with the sign of sorting (and of the seam)."""
    def half(codes):
        out, sg = np.zeros(len(codes), np.int64), np.ones(len(codes))
        for q, c in enumerate(codes):
            m = [i for i in range(V) if c >> i & 1]; t = []
            for i in m:
                x, y = i // Ly + dx, i % Ly + dy
                if anti and (y // Ly) % 2: sg[q] = -sg[q]
                t.append((x % Lx) * Ly + y % Ly)
            sg[q] *= (-1)**sum(t[i] > t[j] for i in range(len(t)) for j in range(i + 1, len(t))); out[q] = sum(1 << i for i in t)
        return out, sg
    (u, su), (d, sd) = half(S.u), half(S.d)
    row = (np.searchsorted(S.u, u)[:, None] * len(S.d) + np.searchsorted(S.d, d)[None]).ravel()
    return sp.csr_matrix(((su[:, None] * sd[None]).ravel(), (row, np.arange(S.n))), shape=(S.n, S.n))
Tx, Ty = translation(1, 0), translation(0, 1)
assert abs(H @ Tx - Tx @ H).max() < 1e-12 and abs(H @ Ty - Ty @ H).max() < 1e-12 and abs(H - H.T).max() < 1e-12
A = H.astype(complex)
for T, phi, w in ((Tx, 0.7, 0.311), (Ty, 1.9, 0.173)): A = A - w * (np.exp(1j * phi) * T + np.exp(-1j * phi) * T.T)
e, v = sla.eigsh(A, k=6, which="SA", tol=1e-12, ncv=60) if S.n > 1500 else np.linalg.eigh(A.toarray())
psi = v[:, int(sys.argv[7]) if sys.argv[7:] else 0]; E = (psi.conj() @ H @ psi).real
print(f"{name} on {Lx}x{Ly}{'A' if anti else ''} {nu}+{nd}: dim {S.n}, E/V {E/V:.9f}, |H psi - E psi| {np.linalg.norm(H @ psi - E * psi):.1e}, translation eigenstate {np.linalg.norm(Tx @ psi - (psi.conj() @ Tx @ psi) * psi):.1e} {np.linalg.norm(Ty @ psi - (psi.conj() @ Ty @ psi) * psi):.1e}", flush=True)
total, by = 0.0, []
flip = lambda p: [(f, [(x, y, 1 - s, d) for x, y, s, d in u]) for f, u in p]
for b in D["blocks"]:
    part = 0.0; full = b["full"] * b["scale"][:, None, None] * b["scale"][None, :, None]
    for turn in (0, 1):
        dn, du = (1 if b["dag"] else -1) * turn, (1 if b["dag"] else -1) * (1 - turn)
        F = Sector(nu + du, nd + dn)
        if not F.n: continue
        polys = [flip(p) for p in b["polys"]] if turn else b["polys"]
        def images(r):
            cols, rows, vals = [], [], []
            for j, p in enumerate(polys):
                for f, u in p:
                    a, c, v_, _ = act([(x + int(r[0]), y + int(r[1]), s, d) for x, y, s, d in u], a0, b0, psi)
                    rows.append(F.find(a, c)); cols.append(np.full(len(a), j)); vals.append(f * v_)
            return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(F.n, len(polys)))
        base = images((0, 0)).conj().T.tocsr()
        dense = F.n * len(polys) < 2.5e7
        if dense: base = base.toarray()
        for k, r in enumerate(b["shifts"]):
            if not full[:, :, k].any(): continue
            G = base @ (images(r).toarray() if dense else images(r)); G = G if dense else G.toarray()
            part += 0.5 * (full[:, :, k] * G).sum()
    by.append(complex(part)); total += part
const = float(open(f"{HERE}/work/{name}.const").read())
n, n0 = (nu + nd) / V, D["q"]["density"]
mu = D["lam"][0] if n != n0 else 0.0
print(f"   blocks {by}; constant {const:.12f} + mu (n - n0) {mu*(n-n0):+.9f} + sum tr Z G = {const + mu*(n-n0) + total.real:.12f}, E/V = {E/V:.12f}, difference {const + mu*(n-n0) + total.real - E/V:+.2e}")
