import numpy as np, scipy.sparse.linalg as sla, scipy.linalg, sys
from tjref import *
Lx, Ly, nh = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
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
Hd = sp_diag = H.diagonal()
print(f"{Lx}x{Ly} nh{nh} exact {w[0]:.6f}", flush=True)
K = np.zeros((N, N))
for i, j in bonds: K[i, j] -= 1; K[j, i] -= 1
stag = np.array([(-1.0) ** (x + y) for x, y in xy])
def E(psi):
    nn = psi @ psi
    return psi @ (H @ psi) / nn, (psi @ gs) ** 2 / nn
def lanczos(psi):
    Hp = H @ psi
    # psi1 = psi + alpha H psi ; optimize alpha
    a = psi; b = Hp
    # minimize <a+alpha b|H|a+alpha b>/<a+alpha b|a+alpha b>
    H2 = H @ b
    A = np.array([[a@a, a@b],[a@b, b@b]]); Bh = np.array([[a@(H@a), a@(H@b)],[a@(H@b), b@H2]])
    ev, vec = scipy.linalg.eigh(Bh, A)
    c = vec[:, 0]
    return c[0]*a + c[1]*b, c[1]/c[0]
best = None
for maf in np.linspace(0, 1.2, 13):
    wu, vu = np.linalg.eigh(K - maf * np.diag(stag))
    wd, vd = np.linalg.eigh(K + maf * np.diag(stag))
    psi = np.array([np.linalg.det(vu[[i for i in range(N) if c[i]==1]][:, :n_up]) * np.linalg.det(vd[[i for i in range(N) if c[i]==2]][:, :n_dn]) for c in B])
    e, ov = E(psi)
    p1, al = lanczos(psi)
    e1, ov1 = E(p1)
    p2, al2 = lanczos(p1)
    e2, ov2 = E(p2)
    print(f"maf {maf:.2f}: FS {e:.5f} ({ov:.3f})  +1LS {e1:.5f} ({ov1:.3f})  +2LS {e2:.5f} ({ov2:.3f})", flush=True)
