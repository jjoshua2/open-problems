import numpy as np, scipy.sparse.linalg as sla, sys, resource, time
from tjref import *
from pairf import *
Lx, Ly, nh = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
N = Lx * Ly
xy = [(x, y) for x in range(Lx) for y in range(Ly)]
idx = {p: k for k, p in enumerate(xy)}
bonds = []
for (x, y) in xy:
    if x + 1 < Lx: bonds.append((idx[(x, y)], idx[(x + 1, y)]))
    if y + 1 < Ly: bonds.append((idx[(x, y)], idx[(x, y + 1)]))
ne = N - nh; n_up = ne // 2; n_dn = ne - n_up
J = 0.4
t0 = time.time()
H, B, bi = hamiltonian(N, bonds, J, n_up, n_dn)
w, v = sla.eigsh(H, k=1, which='SA')
gs = v[:, 0]
print(f"{Lx}x{Ly} nh {nh} up {n_up} dn {n_dn} dim {len(B)} exact {w[0]:.6f} build {time.time()-t0:.1f}s rss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f}MB", flush=True)
def E(psi):
    return psi @ (H @ psi) / (psi @ psi)
for mu in (-1.0, 0.0, 1.0):
  for maf in (0.0, 0.3, 0.8):
    for dx, dy in ((1, -1), (1, 1)):
        U, V, ev, sv = bdgp(N, xy, bonds, mu=mu, dx=dx, dy=dy, maf=maf)
        pf = pairing_F(U, V, n_up)
        psi = np.array([amp(c, N, pf) for c in B])
        nn = psi @ psi
        ov = (psi @ gs) ** 2 / nn if nn > 0 else 0
        print(f"mu {mu} maf {maf} d({dx},{dy}) form {pf[0]} k {0 if pf[0]=='det' else pf[2].shape[1]} svmin {sv[-1]:.3g}: E {E(psi) if nn>0 else float('nan'):.5f} ov2 {ov:.4f}", flush=True)
