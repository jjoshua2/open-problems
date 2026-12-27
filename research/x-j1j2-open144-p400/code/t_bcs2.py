import numpy as np, fit, obcs
L=M=12; N=L*M
f0 = fit.bcs(L, M, 1, 1)
h = obcs.hop(L, M, True); D = obcs.pairing(L, M, True)
A = np.block([[h, D], [D.T, -h]])
e, V = np.linalg.eigh(A)
print(np.round(e[:5],4), np.round(e[N-3:N+3],4))
for lab, cols in [("first", slice(0,N)), ("neg", e< -1e-9)]:
    occ = V[:, cols]; u, v = occ[:N], occ[N:]
    print(lab, occ.shape, np.linalg.cond(u))
    f = v @ np.linalg.pinv(u)
    for g in (f, f.T):
        r = np.median(g/f0); print("  ", np.corrcoef(g.ravel(), f0.ravel())[0,1], np.abs(g/r-f0).max()/np.abs(f0).max())
