"""Python side of pair.cpp: lattices, projected pair states, sampling and error bars.  Energies are totals in S.S units unless a name says per site."""
import ctypes, itertools, os, numpy as np
from numpy.ctypeslib import ndpointer as nd
_l = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libpair.so")); I = ctypes.c_int; ip = nd(np.int32, flags="C"); dp = nd(float, flags="C")
_l.run.argtypes = [I, I, ip, ip, dp, dp, dp, I, I, ctypes.c_long, I, I, I, I, ip, dp, ip, dp]; _l.probe.argtypes = [I, I, ip, ip, dp, dp, dp, I, ip, dp, dp, dp]; _l.derivs.argtypes = [I, dp, I, ip, dp, I, ip, dp]
_l.derivs_full.argtypes = [I, I, ip, ip, dp, dp, dp, I, ip, dp, I, ip, dp]
def factor(t, m=0., q=1., p=2.): return np.array([t, m, q, p], float)
HOST = factor(0.)

class Cell:
    """N sites, bonds [(i, j)], couplings J (one number or one per bond), pair function f (N x N)."""
    def __init__(s, N, bonds, J, f): b = np.array(bonds, np.int32); s.N = N; s.bi = b[:, 0].copy(); s.bj = b[:, 1].copy(); s.J = np.ones(len(b)) * J; s.f = np.ascontiguousarray(f, float)
    def start(s, C, seed=0): r = np.random.default_rng(seed); return np.array([r.permutation(np.repeat([1, -1], s.N // 2)) for _ in range(C)], np.int32)
    def run(s, x, tw, seed, burn, count, thin, full=1, mode=1):
        """-> last configurations, out (chains, count, 4) = E_L, R, F, local energy of psi F, acceptance, configurations.  mode 0 samples the host whatever tw is."""
        x = np.array(x, np.int32); C = len(x); o = np.empty((C, count, 4)); a = np.empty(C); xs = np.empty((C, count, s.N), np.int32); _l.run(s.N, len(s.bi), s.bi, s.bj, s.J, s.f, tw, mode, C, seed, burn, count, thin, full, x, o, xs, a); return x, o, a, xs
    def probe(s, x, tw): x = np.ascontiguousarray(x, np.int32); n, B = len(x), len(s.bi); o = np.empty((n, 4)); r = np.empty((n, B, 3)); e = np.empty(n); _l.probe(s.N, B, s.bi, s.bj, s.J, s.f, tw, n, x, o, r, e); return o, r, e
def fill(h, n): e, v = np.linalg.eigh(h); return v[:, :n], e[n] - e[n - 1]
def mean_se(e): c = e.mean(1); return c.mean(), c.std(ddof=1) / np.sqrt(len(c))
def jack(f, n): al = np.arange(n); j = np.array([f(np.delete(al, i)) for i in al]); return f(al), np.sqrt((n - 1) / n * ((j - j.mean())**2).sum())

def kagome(L, M):
    """Sites in the verifier's order (NetKet's Kagome): cell (x, y) lexicographic, basis a1/2, a2/2, (a1+a2)/2.  Bonds as (i, j, x, y, basis i, basis j, dx, dy)."""
    ix = lambda x, y, s: ((x % L) * M + y % M) * 3 + s
    return [(ix(x, y, s), ix(x + dx, y + dy, r), x, y, s, r, dx, dy) for x in range(L) for y in range(M) for s, r, dx, dy in ((0, 1, 0, 0), (0, 2, 0, 0), (1, 2, 0, 0), (2, 0, 0, 1), (2, 1, 1, 0), (0, 1, 1, -1))]
def dirac(L, M, ax=1, ay=-1):
    """Kagome Heisenberg cell with the projected U(1) Dirac state: no flux in the triangles, pi in the hexagons (L even); ax, ay = +-1 are the spinons' boundary signs."""
    if L % 2: raise ValueError("L must be even")
    b = kagome(L, M); N = 3 * L * M; h = np.zeros((N, N))
    for i, j, x, y, s, r, dx, dy in b:
        g = (-1)**x if (s, r, dx, dy) in ((2, 0, 0, 1), (0, 1, 1, -1)) else 1
        if x + dx >= L: g *= ax
        if y + dy >= M or y + dy < 0: g *= ay
        h[i, j] -= g; h[j, i] -= g
    U, gap = fill(h, N // 2)
    if gap < 1e-6: raise ValueError("open shell")
    return Cell(N, [q[:2] for q in b], 1., U @ U.T * N / 2)
