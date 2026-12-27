import numpy as np, fit, obcs
def modes(L, periodic, anti=False):
    if periodic:
        k = 2*np.pi*(np.arange(L)+(.5 if anti else 0))/L; x = np.arange(L)
        # real basis
        P = []
        for kk in k:
            P.append(np.cos(kk*x)); P.append(np.sin(kk*x))
        P = np.array(P).T; q, _ = np.linalg.qr(P); return q
    n = np.arange(1, L+1); x = np.arange(1, L+1)
    return np.sqrt(2/(L+1))*np.sin(np.pi*np.outer(x, n)/(L+1))
L=M=12
f0 = fit.bcs(L, M, 1, 1)
for per in (True,):
    P = modes(L, per); Phi = np.kron(P, P)
    h = obcs.hop(L, M, per); D = obcs.pairing(L, M, per)
    hd = Phi.T @ h @ Phi; Dd = Phi.T @ D @ Phi
    print("offdiag h", np.abs(hd-np.diag(np.diag(hd))).max(), "D", np.abs(Dd-np.diag(np.diag(Dd))).max())
    xi = np.diag(hd); dd = np.diag(Dd); E = np.hypot(xi, dd)
    g = dd/(xi+E)
    f = (Phi*g) @ Phi.T
    r = np.median(f/f0); print("corr", np.corrcoef(f.ravel(), f0.ravel())[0,1], "rel", np.abs(f/r-f0).max()/np.abs(f0).max(), r)
