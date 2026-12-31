"""Referee's test of ALL rows of the author's expansion tables (not a sample): for every representative entry (i, j, r) of every block,
<O_i' T_r O_j> by Wick's theorem on an 8x8 cell must equal (table row) . (basis moments), the basis moments being computed by Wick's theorem as well.
States: mixed Gaussian states with random occupations f_up(k), f_dn(k) in [0, 1] that share the symmetry of the square, averaged over spin rotations."""
import sys, time
sys.path.insert(0, "/tmp/brk_c")
import numpy as np
import certify, proof, relax
from wick_run import means
name = sys.argv[1]
q, P, z, lam = certify.load(name)
names = P.words.names()
known = P.B.shape[1]
UP, DN = 0, 1

def moment(v):
    """The operator whose mean is a basis moment: creation operators in the order of the sites, then annihilation operators; unpaired spins follow the ballot pattern
    (creation: 1 = up; annihilation: 1 = c_down, 0 = -c_up)."""
    sites = [((v[4*j], v[4*j+1]), v[4*j+2], v[4*j+3]) for j in range(8) if v[4*j+2] or v[4*j+3]]
    single = sum(c == 1 for _, c, _ in sites) + sum(a == 1 for _, _, a in sites)
    pats = []
    for p in range(1 << single):
        lev, ok = 0, True
        for j in range(single):
            lev += 1 if p >> j & 1 else -1
            ok &= lev >= 0
        if ok and lev == 0: pats.append(p)
    pat = pats[v[32]]; at = 0; w = []; s = 1.0
    for a, c, _ in sites:
        if c == 1: w.append((*a, UP if pat >> at & 1 else DN, 1)); at += 1
        elif c == 2: w += [(*a, UP, 1), (*a, DN, 1)]
    for a, _, c in sites:
        if c == 1:
            up = not (pat >> at & 1); at += 1
            w.append((*a, UP if up else DN, 0)); s *= -1 if up else 1
        elif c == 2: w += [(*a, UP, 0), (*a, DN, 0)]
    return [(s, [tuple(int(t) for t in o) for o in w])]

def state(rng, L=8):
    x, y = np.meshgrid(np.arange(L), np.arange(L), indexing="ij"); x, y = x.ravel(), y.ravel()
    k = 2*np.pi*np.arange(L)/L
    def g():
        f = rng.random((L, L)); f = f + f.T
        idx = (-np.arange(L)) % L
        f = f + f[idx]; f = f + f[:, idx]; f = f / f.max() * rng.uniform(0.5, 1)
        f = np.clip((f - f.min()) / (f.max() - f.min()), 0, 1)
        m = np.zeros((L*L, L*L))
        for a in range(L):
            for b in range(L):
                m += f[a, b] * np.cos(k[a]*(x[:, None]-x) + k[b]*(y[:, None]-y)) / L**2
        return m
    A, B = g(), g()
    t, w = np.polynomial.legendre.leggauss(5); out = []
    for c, ww in zip(t, w):
        b = np.arccos(c)/2; R = np.array([[np.cos(b), -np.sin(b)], [np.sin(b), np.cos(b)]])
        M = np.zeros((2*L*L,)*2); M[:L*L, :L*L] = A; M[L*L:, L*L:] = B
        K = np.kron(R, np.eye(L*L)); out.append((ww/2, K @ M @ K.T))
    return out

polys, entries, cut = [], [], []
P.rescale(scales=[np.ones(b.n) for b in P.blocks]).center(middle=np.zeros_like(next(b.middle for b in P.blocks if b.one)))
for b in P.blocks:
    base = len(polys)
    polys += [[(float(a), [tuple(int(t) for t in o) for o in u]) for a, u in p] for p in b.polys]
    i, j, r = b.rows
    entries.append(np.stack([base + i, base + j, r[:, 0], r[:, 1]], axis=1)); cut.append(len(i))
    if b.one: ones = (base, b.n)
base = len(polys)
polys += [moment(v) for v in names[:known]]
entries.append(np.array([[-1, base + m, 0, 0] for m in range(known)]))
entries.append(np.array([[-1, ones[0] + m, 0, 0] for m in range(ones[1])]))
entries = np.concatenate(entries)
for seed in range(int(sys.argv[2])):
    t = time.time()
    res = means(8, 8, False, state(np.random.default_rng(seed)), False, polys, entries, "tables")
    pos = sum(cut); y = res[pos: pos + known]; one = res[pos + known:]
    assert abs(y[0] - 1) < 1e-12
    print(f"{name} state {seed}: {known} moments, |y| <= {abs(y[1:]).max():.3f}, below 1e-12: {(abs(y) < 1e-12).sum()}, {time.time()-t:.0f}s", flush=True)
    at = 0
    for b, A, n in zip(P.blocks, P.A, cut):
        g = res[at: at + n]; at += n
        d = A[:n] @ y - g
        line = f"   {b.name:3s} {n:6d} entries, largest |mean| {abs(g).max():.3f}, largest error {abs(d).max():.1e}"
        if b.one: line += f", means of the operators {abs(A[n+1:] @ y - one).max():.1e}"
        print(line, flush=True)
