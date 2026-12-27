import numpy as np, scipy.sparse.linalg as sla
from tjref import *
for iid, Lx, Ly in [("tJ/square_16_O_h2_J0.4", None, None)]:
    inst = load(iid); cl, p = cluster(inst)
    N = inst["n_sites"]; bonds = [(i, j) for i, j, s in cl["nn"]]
    H, B, idx = hamiltonian(N, bonds, p["J"], p["n_up"], p["n_dn"])
    w = sla.eigsh(H, k=1, which='SA', return_eigenvectors=False)
    print(iid, len(B), w[0], [r['energy'] for r in inst['rows']])
