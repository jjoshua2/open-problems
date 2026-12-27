import numpy as np
from tjref import *
from ansatz import *
inst = load("tJ/square_16_O_h2_J0.4"); cl, p = cluster(inst)
N = 16; xy = [tuple(q) for q in cl["pos"]]
bonds = [(i, j) for i, j, s in cl["nn"]]
for mu, maf in [(-1,0.5),(-1,0.0),(0.3,0.2)]:
    K = np.zeros((N, N))
    for i, j in bonds: K[i, j] -= 1; K[j, i] -= 1
    stag = np.array([(-1.0) ** (x + y) for x, y in xy])
    D = np.zeros((N, N))
    for i, j in bonds:
        s = 1 if xy[i][0] != xy[j][0] else -1
        D[i, j] += s; D[j, i] += s
    M = np.zeros((2 * N, 2 * N))
    M[:N, :N] = K - mu * np.eye(N) - maf * np.diag(stag)
    M[N:, N:] = -(K - mu * np.eye(N)) - maf * np.diag(stag)
    M[:N, N:] = D; M[N:, :N] = D.T
    w, v = np.linalg.eigh(M)
    occ = w < 0
    U = v[:N, occ]; V = v[N:, occ]
    print(mu, maf, 'evals', np.round(w, 4), 'nocc', occ.sum(), 'sv(U)', np.round(np.linalg.svd(U, compute_uv=False), 5))
# null vectors of U
UU, ss, vt = np.linalg.svd(U)
nullU = UU[:, ss < 1e-8]
print('null U', np.round(nullU.T, 3))
# rows of V on those
print('V^T null', np.round((V.T @ nullU).T, 3))
# left null
Uu, ss2, vt2 = np.linalg.svd(U.T)
