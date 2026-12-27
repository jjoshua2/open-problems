import numpy as np, sys
sys.path.insert(0, '../src')
from ed import cluster, hamiltonian
from scipy.optimize import minimize
import scipy.sparse.linalg as spla

def sublat(co):
    return np.array([(x + 2 * y) % 3 for x, y in co])

def dist2(co, i, j, Lx, Ly, bc):
    dx = co[j][0] - co[i][0]; dy = co[j][1] - co[i][1]
    best = 1e9
    ar = (-1, 0, 1) if bc == 'P' else (0,)
    for a in ar:
        for b in ar:
            ex = dx + a * Lx; ey = dy + b * Ly
            X = ex + 0.5 * ey; Y = np.sqrt(3) / 2 * ey
            best = min(best, X * X + Y * Y)
    return best

def spins(st, N):
    return np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)

def varE(psi, Hd, N):
    return (np.vdot(psi, Hd @ psi) / np.vdot(psi, psi)).real / N

def lanc(psi, Hd, k, N):
    V = [psi / np.linalg.norm(psi)]
    for _ in range(k):
        w = Hd @ V[-1]
        for v in V: w = w - v * np.vdot(v, w)
        for v in V: w = w - v * np.vdot(v, w)
        nw = np.linalg.norm(w)
        if nw < 1e-12: break
        V.append(w / nw)
    V = np.array(V).T
    return np.linalg.eigvalsh(V.conj().T @ (Hd @ V))[0].real / N

for Lx, Ly, bc in [(3, 4, 'P'), (3, 4, 'O'), (4, 4, 'P'), (4, 4, 'O')]:
    co, b = cluster(Lx, Ly, bc); N = Lx * Ly
    st, H = hamiltonian(N, b); Hd = H.tocsr()
    e0 = spla.eigsh(H, k=1, which="SA", return_eigenvectors=False)[0] / N
    S = spins(st, N)
    sub = sublat(co)
    # shells
    keys = {}; shell = np.full((N, N), -1)
    for i in range(N):
        for j in range(i + 1, N):
            k = round(dist2(co, i, j, Lx, Ly, bc), 6)
            keys.setdefault(k, len(keys)); shell[i, j] = shell[j, i] = keys[k]
    K = len(keys)
    corr = np.zeros((len(S), K))
    for i in range(N):
        for j in range(i + 1, N):
            corr[:, shell[i, j]] += S[:, i] * S[:, j]
    print('==', Lx, Ly, bc, 'exact %.6f' % e0, 'shells', K, 'sub counts', np.bincount(sub))
    for scale in [1.0, -1.0, 0.5]:
        ph = np.exp(1j * scale * 2 * np.pi / 3 * (S * sub[None, :]).sum(1) / 2)
        base = varE(ph, Hd, N)
        def energy(v):
            return varE(ph * np.exp(corr @ v), Hd, N)
        res = minimize(energy, np.zeros(K), method='Nelder-Mead', options=dict(maxiter=600, xatol=1e-5, fatol=1e-9))
        psi = ph * np.exp(corr @ res.x)
        print('  phase %.1f  bare %.6f  +jastrow %.6f  L1 %.6f  L2 %.6f' % (scale, base, res.fun, lanc(psi, Hd, 1, N), lanc(psi, Hd, 2, N)))
