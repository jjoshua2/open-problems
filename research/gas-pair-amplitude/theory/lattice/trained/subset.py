"""the two-body response fitted again together with H on the parent: refit.py U"""
import sys, time; U = float(sys.argv[1]); sys.path.insert(0, '/home/user/open-problems/research/gas-pair-amplitude/theory/lattice'); import numpy as np, ed
t = time.time(); H = lambda M: ed.H(M, U); dot = lambda a, b: float((a * b).sum()); M0 = np.load('tr_%g.npy' % U); M0 /= np.linalg.norm(M0); X = np.load('/home/user/scratch/lattice/psi_%g.npy' % U); X /= np.linalg.norm(X); E0 = dot(X, H(X)); Ep = dot(M0, H(M0)); sh = M0.shape
A = np.load('/tmp/A_%g.npy' % U); A = A[(A ** 2).sum(1) > 1e-10]; 
def sq(V): V = V.astype(np.float64); return V / np.linalg.norm(V)
base = [M0] + [a.reshape(sh) for a in A]; h0 = H(M0); T0 = h0 - U * ed.dbl * M0
import types
occ, occr, N = ed.occ, ed.occ[ed.reps].astype(float), 16; hops = {}
for s in range(N):
    x, y = s % 4, s // 4
    for ia, q in enumerate((ed.site(x + 1, y), ed.site(x, y + 1), ed.site(x - 1, y), ed.site(x, y - 1))):
        k = np.where((occ[:, s] == 1) & (occ[:, q] == 0))[0]; new = ed.conf[k].copy(); new[new == s] = q; hops[s, ia] = (k, ed.at[(1 << new).sum(1)], ed.parity(new), q)
swap = lambda Q: ed.full(Q).T[:, ed.reps]; sg = np.sign(dot(swap(M0), M0))
def split(M):                                                        # kinetic term split by double occupancy at both ends
    o = [np.zeros(sh) for _ in range(4)]
    for (s, ia), (k, a2, p, q) in hops.items():
        z = p[:, None] * M[a2]
        for j, w in enumerate(((1 - occr[:, s]) * (1 - occr[:, q]), occr[:, s] * (1 - occr[:, q]), (1 - occr[:, s]) * occr[:, q], occr[:, s] * occr[:, q])): o[j][k] += z * w[None]
    return [v + sg * swap(v) for v in o]
def part(sel, spins=2):
    o = np.zeros(sh)
    for (s, ia), (k, a2, p, q) in hops.items():
        if sel(s, ia, q): o[k] += p[:, None] * M0[a2]
    return o + sg * swap(o) if spins == 2 else o
sp = split(M0)
col = lambda s: (s % 4 + s // 4) % 2
ex = [h0, T0] + sp + [sp[1] + sp[2], sp[0] + sp[3], part(lambda s, ia, q: ia % 2 == 0), part(lambda s, ia, q: col(s) == 0), part(lambda s, ia, q: s < 4 or q < 4), part(lambda s, ia, q: s // 4 < 2 and q // 4 < 2)]
names = ['H', 'T', 'T00', 'T10', 'T01', 'T11', 'T10+T01 (hops that make or break a doublon)', 'T00+T11', 'hops along x', 'hops onto one sublattice', 'hops touching one row', 'hops inside half the cell']; n = len(base)
def orth(v, us):
    v = sq(v)
    for _ in range(2):
        for u in us: v = v - dot(u, v) * u
    return v / np.linalg.norm(v)
qx = [M0]
ex = [orth(v, [M0]) for v in ex]
V = np.stack([sq(v).astype(np.float32).ravel() for v in base + ex]); HV = np.stack([H(v.reshape(sh).astype(float)).ravel().astype(np.float32) for v in V]); S = np.empty((len(V),) * 2); h = S.copy()
for a in range(len(V)): S[a] = V @ V[a]; h[a] = V @ HV[a]
h = (h + h.T) / 2; print('U %g parent misses %.6f, %d response numbers, %.0f s' % (U, Ep - E0, n - 1, time.time() - t), flush=True)
def low(ix, cut=3e-5):
    s_, h_ = S[np.ix_(ix, ix)], h[np.ix_(ix, ix)]; w, z = np.linalg.eigh(s_); k = w > cut; x = z[:, k] / np.sqrt(w[k]); return np.linalg.eigvalsh(x.T @ h_ @ x)[0] - E0
R = list(range(n)); r0 = low(R); r1 = r0 - low(R + [n])
for j, nm in enumerate(names): e = low(R + [n + j]); print('%-46s closes %.1f%% of what the response leaves, %.2f of the full term' % (nm, 100 * (1 - e / r0), (r0 - e) / r1), flush=True)
