"""Honeycomb 7x7 J1-J2: geometry, symmetry classes of the pair function, Marshall sign, starting states."""
import numpy as np, cells
MARSHALL_CLASSES = False
L, M, _b, _J, G = cells.honeycomb(7, 7, 0.2)
N = 98
def bonds(J2):
    _, _, b, J, _ = cells.honeycomb(7, 7, J2); return np.array(b), np.array(J)
BONDS, JJ = bonds(0.2)
CX = np.array([(i // 2) // M for i in range(N)]); CY = np.array([(i // 2) % M for i in range(N)])
SUB = np.arange(N) % 2          # 0 = A (even sites), 1 = B (odd sites)
ETA = np.where(SUB == 1, -1.0, 1.0)   # only used for the Marshall sign itself   # Marshall sign (-1)^{up spins on B} = prod_{up i} ETA[i]

def site(x, y, s): return 2 * ((x % L) * M + (y % M)) + s

def classes(sym="t"):
    """f(up i, down j) = sg[i,j] v[cls[i,j]] on the Marshall-absorbed table fm[i,j] = ETA[i] f0[i,j], f0 symmetric and translation invariant.
    sym: 't' translations only; 'ts' also the singlet condition f0(i,j) = f0(j,i) (so fm[j,i] = ETA[i] ETA[j] fm[i,j]);
    'tsp' also inversion (x, y, s) -> (-x, -y, 1 - s), which swaps the sublattices."""
    E = ETA if MARSHALL_CLASSES else np.ones(N)
    perms = []
    ops = [lambda x, y, s: (x, y, s)]
    if "p" in sym: ops.append(lambda x, y, s: (-x, -y, 1 - s))
    maps = []
    for op in ops:
        p = np.array([site(*op(CX[i], CY[i], SUB[i])) for i in range(N)])
        for tx in range(L):
            for ty in range(M):
                maps.append(np.array([site(CX[p[i]] + tx, CY[p[i]] + ty, SUB[p[i]]) for i in range(N)]))
    lab = np.full((N, N), -1, np.int64); sg = np.zeros((N, N)); k0 = 0
    order = []
    for i in range(N):
        for j in range(N):
            if lab[i, j] >= 0: continue
            k = k0; k0 += 1; stack = [(i, j, 1.0)]; lab[i, j] = k; sg[i, j] = 1.0; members = {}
            bad = False
            while stack:
                a, b, s = stack.pop()
                if (a, b) in members:
                    if members[(a, b)] != s: bad = True
                    continue
                members[(a, b)] = s
                for p in maps:
                    stack.append((p[a], p[b], s))
                if "s" in sym:
                    # fm[b, a] = ETA[a] ETA[b] fm[a, b]
                    stack.append((b, a, s * E[a] * E[b]))
            for (a, b), s in members.items(): lab[a, b] = k; sg[a, b] = s
            if bad:
                for (a, b) in members: lab[a, b] = -1; sg[a, b] = 0
    u = np.unique(lab[lab >= 0]); remap = -np.ones(lab.max() + 1, np.int64); remap[u] = np.arange(len(u))
    lab2 = np.where(lab >= 0, remap[np.maximum(lab, 0)], -1)
    return lab2.astype(np.int32), sg

def table(v, cls, sg): return np.ascontiguousarray(np.where(cls >= 0, v[np.maximum(cls, 0)], 0.) * sg)
def project(fm, cls, sg):
    K = cls.max() + 1; ok = cls >= 0
    return np.bincount(cls[ok], (fm * sg)[ok], K) / np.bincount(cls[ok], minlength=K)

def fermi(delta=0.0, marshall=True):
    """projected honeycomb Fermi sea; delta > 0 adds a staggered field (Neel-ordered host)."""
    h = np.zeros((N, N)); nn = BONDS[JJ == 1]
    for i, j in nn: h[i, j] = h[j, i] = -1
    h += np.diag(delta * np.where(SUB == 0, 1, -1))
    e, U = np.linalg.eigh(h); occ = U[:, :N // 2]; f0 = occ @ occ.T
    return np.ascontiguousarray(f0 * (ETA[:, None] if marshall else 1.0))
