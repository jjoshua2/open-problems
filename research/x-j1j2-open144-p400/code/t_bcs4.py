import numpy as np, fit, obcs
def modes(L, periodic):
    if periodic:
        k = 2*np.pi*np.arange(L)/L; x = np.arange(L)
        return np.exp(1j*np.outer(x, k))/np.sqrt(L)
    n = np.arange(1, L+1); x = np.arange(1, L+1)
    return np.sqrt(2/(L+1))*np.sin(np.pi*np.outer(x, n)/(L+1))
def fbcs(L, M, periodic, d=1., dxy=0., mu=0., floor=.05):
    P = modes(L, periodic); Q = modes(M, periodic); Phi = np.kron(P, Q)
    h = obcs.hop(L, M, periodic); D = obcs.pairing(L, M, periodic, d=d)
    hd = Phi.conj().T @ h @ Phi; Dd = Phi.conj().T @ D @ Phi
    print("offdiag h", np.abs(hd-np.diag(np.diag(hd))).max(), "D", np.abs(Dd-np.diag(np.diag(Dd))).max())
    xi = np.diag(hd).real - mu; dd = np.diag(Dd).real
    E = np.hypot(xi, dd); dd = np.where(np.abs(dd) < floor, floor, dd); E = np.hypot(xi, dd); g = dd/(xi+E)
    return ((Phi*g) @ Phi.conj().T).real
L=M=12
f0 = fit.bcs(L, M, 1, 1, dxy=0.)
f = fbcs(L, M, True)
r = np.median(f/f0); print("corr", np.corrcoef(f.ravel(), f0.ravel())[0,1], "rel", np.abs(f/r-f0).max()/np.abs(f0).max(), r)
