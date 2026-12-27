"""Sine-mode (open) or plane-wave (periodic) singlet d-wave BCS pair function, with optional staggered field."""
import numpy as np
def modes(L, periodic):
    if periodic:
        k = 2*np.pi*np.arange(L)/L; x = np.arange(L); return np.exp(1j*np.outer(x, k))/np.sqrt(L)
    n = np.arange(1, L+1); x = np.arange(1, L+1); return (np.sqrt(2/(L+1))*np.sin(np.pi*np.outer(x, n)/(L+1))).astype(complex)
def fbcs(L, M, periodic, d=1., dxy=0., mu=0., floor=.05, stag=0.):
    P = modes(L, periodic); Q = modes(M, periodic); Phi = np.kron(P, Q); N = L*M
    import obcs
    h = obcs.hop(L, M, periodic); D = obcs.pairing(L, M, periodic, d=d)
    if dxy:
        ix = lambda x, y: (x % L)*M + y % M
        for x in range(L):
            for y in range(M):
                for dx, dy, w in ((1, 1, dxy), (1, -1, -dxy)):
                    if periodic or (0 <= x+dx < L and 0 <= y+dy < M):
                        i, j = ix(x, y), ix(x+dx, y+dy); D[i, j] += w; D[j, i] += w
    if stag == 0:
        hd = Phi.conj().T @ h @ Phi; Dd = Phi.conj().T @ D @ Phi
        off = max(np.abs(hd-np.diag(np.diag(hd))).max(), np.abs(Dd-np.diag(np.diag(Dd))).max())
        xi = np.diag(hd).real - mu; dd = np.diag(Dd).real; dd = np.where(np.abs(dd) < floor, floor*np.where(dd < 0, -1, 1), dd)
        E = np.hypot(xi, dd); g = dd/(xi+E)
        return ((Phi*g) @ Phi.conj().T).real, off
    # BdG in the mode basis, full
    hm = Phi.conj().T @ h @ Phi; Dm = Phi.conj().T @ D @ Phi
    s = np.array([(-1)**(i//M + i % M) for i in range(N)])*stag; sm = Phi.conj().T @ np.diag(s) @ Phi
    A = np.block([[hm - mu*np.eye(N) + sm, Dm], [Dm.conj().T, -(hm - mu*np.eye(N)) + sm]])
    e, V = np.linalg.eigh(A); occ = V[:, e < 0]; u, v = occ[:N], occ[N:]
    gm = v @ np.linalg.pinv(u)
    return (Phi @ gm @ Phi.conj().T).real, 0.
