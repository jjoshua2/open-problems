import numpy as np, scipy.sparse.linalg as sla, sys
from tjref import *
from ansatz import *
iid = "tJ/square_16_O_h2_J0.4"
inst = load(iid); cl, p = cluster(inst)
N = inst["n_sites"]; xy = [tuple(q) for q in cl["pos"]]
bonds = [(i, j) for i, j, s in cl["nn"]]
H, B, idx = hamiltonian(N, bonds, p["J"], p["n_up"], p["n_dn"])
w, v = sla.eigsh(H, k=1, which='SA')
gs = v[:, 0]
print("exact", w[0])
def energy(psi):
    nrm = psi @ psi
    return psi @ (H @ psi) / nrm
def state(F, order):
    psi = np.zeros(len(B))
    for k, c in enumerate(B):
        ld, s = log_amp(c, N, F)
        psi[k] = s * np.exp(ld) if np.isfinite(ld) else 0.0
    return psi
for mu in (-2, -1, 0, 1):
  for maf in (0.0, 0.5, 1.0):
    F = bdg_pairing(N, xy, bonds, mu=mu, delta=1.0, maf=maf)
    psi = state(F, 0)
    ov = (psi @ gs) ** 2 / (psi @ psi)
    print(f"mu {mu} maf {maf}: E {energy(psi):.5f} overlap2 {ov:.4f}")
