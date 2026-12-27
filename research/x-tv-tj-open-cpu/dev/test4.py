import numpy as np, scipy.sparse.linalg as sla, sys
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
ne = N - nh; n_up = ne // 2; n_dn = ne - n_up
H, B, bi = hamiltonian(N, bonds, 0.4, n_up, n_dn)
w, v = sla.eigsh(H, k=1, which='SA'); gs = v[:, 0]
print("exact", w[0])
def E(psi):
    nn = psi @ psi
    return (psi @ (H @ psi) / nn, (psi @ gs) ** 2 / nn) if nn > 0 else (np.nan, 0)
K = np.zeros((N, N))
for i, j in bonds: K[i, j] -= 1; K[j, i] -= 1
stag = np.array([(-1.0) ** (x + y) for x, y in xy])
for maf in (0, 0.5, 1.0):
    wu, vu = np.linalg.eigh(K - maf * np.diag(stag))
    wd, vd = np.linalg.eigh(K + maf * np.diag(stag))
    def fs(c):
        ups = [i for i in range(N) if c[i] == 1]; dns = [i for i in range(N) if c[i] == 2]
        return np.linalg.det(vu[ups][:, :n_up]) * np.linalg.det(vd[dns][:, :n_dn])
    psi = np.array([fs(c) for c in B])
    print("AF fermi sea maf", maf, E(psi))
# pairing: try F = U V^{-1} and transpose variants, and sign flips
for mu in (-1.0, 0.0):
  for maf in (0.0, 0.5):
    U, V, ev, sv = bdgp(N, xy, bonds, mu=mu, dx=1, dy=-1, maf=maf)
    for name, F in (("VU-1", V @ np.linalg.pinv(U)), ("UV-1", U @ np.linalg.pinv(V)), ("(VU-1)T", (V @ np.linalg.pinv(U)).T)):
        psi = np.array([np.linalg.det(F[np.ix_([i for i in range(N) if c[i]==1], [i for i in range(N) if c[i]==2])]) for c in B])
        print(f"mu {mu} maf {maf} {name}: {E(psi)}")
