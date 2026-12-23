"""Small Hubbard tori: symmetric basis, Hamiltonian, exact energy."""
import numpy as np, ctypes as ct, itertools, os
import scipy.sparse as sp, scipy.sparse.linalg as sla
lib = ct.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lat.so")); lib.build.restype = ct.c_int64
P = lambda a: a.ctypes.data_as(ct.c_void_p); I = ct.c_int
CELLS = {"4x4": ((4, 0), (0, 4)), "r10": ((3, 1), (-1, 3)), "r18": ((3, 3), (3, -3)), "r8": ((2, 2), (2, -2)), "6x2": ((6, 0), (0, 2))}
class Cell:
    def __init__(s, name, N, U, irrep="A1", solve=True):
        (a, b), (c, d) = s.T = CELLS[name]; s.name, s.N, s.U, s.irrep = name, N, U, irrep; det = abs(a * d - b * c); s.L = L = det
        T = np.array(s.T); Ti = np.linalg.inv(T)
        def red(v): f = np.asarray(v) @ Ti; f = f - np.floor(f + 1e-9); return tuple(np.rint(f @ T).astype(int))
        sites = []; seen = {}
        for v in itertools.product(range(-6, 7), repeat=2):
            r = red(v)
            if r not in seen: seen[r] = len(sites); sites.append(r)
        assert len(sites) == L; s.sites = np.array(sites); ix = lambda v: seen[red(v)]; s.ix = ix
        # minimum images of every pair vector
        sh = [np.array(m) @ T for m in itertools.product((-2, -1, 0, 1, 2), repeat=2)]
        s.im = [[None] * L for _ in range(L)]
        for i in range(L):
            for j in range(L):
                c_ = [s.sites[j] - s.sites[i] + x for x in sh]; m = min(int(v @ v) for v in c_); s.im[i][j] = [v for v in c_ if v @ v == m]
        s.r2 = np.array([[s.im[i][j][0] @ s.im[i][j][0] for j in range(L)] for i in range(L)]); s.shells = sorted(set(s.r2.ravel()) - {0})
        rots = [np.array(m) for m in ([[1, 0], [0, 1]], [[0, 1], [-1, 0]], [[-1, 0], [0, -1]], [[0, -1], [1, 0]])]; refl = np.array([[1, 0], [0, -1]]); ch = {"A1": (1, 1), "B1": (-1, 1), "A2": (1, -1), "B2": (-1, -1)}[irrep]
        ops = [(m, ch[0] ** k) for k, m in enumerate(rots)] + [(m @ refl, ch[0] ** k * ch[1]) for k, m in enumerate(rots)]
        isop = lambda m: all(red(t @ m) == (0, 0) for t in T); s.ops = ops = [(m, x) for m, x in ops if isop(m)]
        perm = []; chi = []
        for m, x in ops:
            for t in sites: perm.append([ix(v @ m + np.array(t)) for v in s.sites]); chi.append(x)
        s.perm = np.array(perm, np.int32); s.chi = np.array(chi, float); s.nG = len(chi)
        s.R = lib.build(I(L), I(N), I(s.nG), P(s.perm), P(s.chi)); s.u = np.zeros(s.R, np.uint32); s.d = s.u.copy(); s.w = np.zeros(s.R); lib.states(P(s.u), P(s.d), P(s.w))
        bonds = np.array([[i, ix(s.sites[i] + np.array(e))] for i in range(L) for e in ((1, 0), (0, 1))], np.int32); mx = 8 * N
        cnt = np.zeros(s.R, np.int32); col = np.full((s.R, mx), -1, np.int32); val = np.zeros((s.R, mx), np.float32); lib.ham(I(len(bonds)), P(bonds), I(mx), P(cnt), P(col), P(val))
        m = np.arange(mx)[None] < cnt[:, None]; ptr = np.concatenate([[0], np.cumsum(cnt)]); s.K = sp.csr_matrix((val[m].astype(float), col[m], ptr), shape=(s.R, s.R)); del col, val, m
        s.dbl = np.bitwise_count(s.u & s.d).astype(float); s.sw = np.sqrt(s.w)
        # symmetric form acting on sqrt(w) psi
        s.H = (sp.diags(s.sw) @ s.K @ sp.diags(1 / s.sw)).tocsr() + sp.diags(U * s.dbl)
        s.kp, s.kc, s.kv, s.dg = s.K.indptr.astype(np.int32), s.K.indices.astype(np.int32), s.K.data.astype(np.float32), U * s.dbl
        s.E0 = None
        if solve: e, v = sla.eigsh(s.H, k=1, which="SA", tol=1e-9); s.E0 = e[0]; s.v0 = v[:, 0]
        occ = lambda x: ((x[:, None] >> np.arange(L, dtype=np.uint32)) & 1).astype(np.float64); u, d = occ(s.u), occ(s.d); s.q = u + d - 1; s.s = u - d; s.p = s.q ** 2
    def mul(s, X):
        X = np.ascontiguousarray(X); Y = np.empty_like(X); lib.spmm(ct.c_int64(s.R), P(s.kp), P(s.kc), P(s.kv), P(s.sw), P(s.dg), I(1 if X.ndim == 1 else X.shape[1]), P(X), P(Y)); return Y
if __name__ == "__main__":
    import time
    for name, N, U in (("4x4", 5, 8), ("r8", 4, 8), ("r10", 4, 8), ("r10", 5, 8), ("r18", 5, 8), ("4x4", 7, 8)):
        for ir in ("A1", "B1", "A2", "B2") if name not in ("r10",) else ("A1", "B1"):
            t = time.time(); c = Cell(name, N, U, ir); print(name, N, U, ir, "dim", c.R, "norm", c.w.sum(), "asym", abs(c.H - c.H.T).max(), "E0 %.6f  /site %.6f" % (c.E0, c.E0 / c.L), "%.1fs" % (time.time() - t), flush=True)
