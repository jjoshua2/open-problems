import numpy as np, scipy.sparse.linalg as sla, sys
from tjref import *
from pairf import *
iid = sys.argv[1]
inst = load(iid); cl, p = cluster(inst)
N = inst["n_sites"]; xy = [tuple(q) for q in cl["pos"]]
bonds = [(i, j) for i, j, s in cl["nn"]]
H, B, idx = hamiltonian(N, bonds, p["J"], p["n_up"], p["n_dn"])
w, v = sla.eigsh(H, k=1, which='SA')
gs = v[:, 0]
print(iid, "dim", len(B), "exact", w[0], flush=True)
M = p["n_up"]
def E(psi):
    return psi @ (H @ psi) / (psi @ psi)
for mu in (-1.0, 0.0, 1.0):
  for maf in (0.0, 0.3, 0.8):
    for dx, dy in ((1, -1), (1, 1)):
        U, V, ev, sv = bdgp(N, xy, bonds, mu=mu, dx=dx, dy=dy, maf=maf)
        pf = pairing_F(U, V, M)
        psi = np.array([amp(c, N, pf) for c in B])
        ov = (psi @ gs) ** 2 / (psi @ psi) if psi @ psi > 0 else 0
        print(f"mu {mu} maf {maf} d({dx},{dy}) form {pf[0]} k {0 if pf[0]=='det' else pf[2].shape[1]} svmin {sv[-1]:.3g}: E {E(psi):.5f} ov2 {ov:.4f}", flush=True)
