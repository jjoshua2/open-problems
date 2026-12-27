import numpy as np, scipy.sparse.linalg as sla, sys, itertools
from tjref import *
from pairf import *
Lx, Ly, nh = 3, 4, 2
N = Lx * Ly
xy = [(x, y) for x in range(Lx) for y in range(Ly)]
idx = {p: k for k, p in enumerate(xy)}
bonds = []
for (x, y) in xy:
    if x + 1 < Lx: bonds.append((idx[(x, y)], idx[(x + 1, y)]))
    if y + 1 < Ly: bonds.append((idx[(x, y)], idx[(x, y + 1)]))
n_up = n_dn = (N - nh) // 2
H, B, bi = hamiltonian(N, bonds, 0.4, n_up, n_dn)
w, v = sla.eigsh(H, k=1, which='SA'); gs = v[:, 0]
def E(psi):
    nn = psi @ psi
    return (psi @ (H @ psi) / nn, (psi @ gs) ** 2 / nn) if nn > 0 else (np.nan, 0)
best = []
for mu in np.linspace(-3, 3, 13):
  for maf in (0.0, 0.2, 0.4, 0.8, 1.5):
    for dx, dy in ((1, -1), (1, 1), (1, 0)):
      for side in ('low', 'high'):
        K = np.zeros((N, N))
        for i, j in bonds: K[i, j] -= 1; K[j, i] -= 1
        stag = np.array([(-1.0) ** (x + y) for x, y in xy])
        D = np.zeros((N, N))
        for i, j in bonds:
            s = dx if xy[i][0] != xy[j][0] else dy
            D[i, j] += s; D[j, i] += s
        M = np.zeros((2 * N, 2 * N))
        M[:N, :N] = K - mu * np.eye(N) - maf * np.diag(stag)
        M[N:, N:] = -(K - mu * np.eye(N)) - maf * np.diag(stag)
        M[:N, N:] = D; M[N:, :N] = D.T
        ww, vv = np.linalg.eigh(M)
        occ = np.argsort(ww)[:N] if side == 'low' else np.argsort(ww)[N:]
        U = vv[:N, occ]; V = vv[N:, occ]
        F = U @ np.linalg.pinv(V, rcond=1e-10)
        psi = np.array([np.linalg.det(F[np.ix_([i for i in range(N) if c[i]==1], [i for i in range(N) if c[i]==2])]) for c in B])
        e, ov = E(psi)
        best.append((e, ov, mu, maf, dx, dy, side))
best.sort(key=lambda z: z[0] if np.isfinite(z[0]) else 1e9)
for b in best[:12]: print("E %.5f ov %.4f mu %.2f maf %.1f d(%g,%g) %s" % b)
