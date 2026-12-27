import numpy as np, sys
sys.path.insert(0, 'src')
from ed import cluster, hamiltonian
from ansatz import *
from scipy.optimize import minimize

def dist(co, i, j):
    dx = co[j][0]-co[i][0]; dy = co[j][1]-co[i][1]
    X = dx + 0.5*dy; Y = np.sqrt(3)/2*dy
    return X*X+Y*Y

for Lx, Ly, bc in [(4,4,'O'), (3,4,'O')]:
    co, b = cluster(Lx, Ly, bc); N = Lx*Ly
    st, H = hamiltonian(N, b)
    S = np.array([[1 if (int(s)>>i)&1 else -1 for i in range(N)] for s in st], dtype=np.int8)
    psi0 = det_amp(np.real(proj_f(hopping(co, b, Lx, Ly, bc, 'pi', 1, 1))[0]), S, True).real
    # shells by distance
    keys = {}
    shell = np.full((N, N), -1)
    for i in range(N):
        for j in range(i+1, N):
            k = round(dist(co, i, j), 6)
            if k not in keys: keys[k] = len(keys)
            shell[i, j] = shell[j, i] = keys[k]
    K = len(keys)
    corr = np.zeros((len(S), K))
    for i in range(N):
        for j in range(i+1, N):
            corr[:, shell[i, j]] += S[:, i] * S[:, j]
    def energy(v):
        psi = psi0 * np.exp(corr @ v)
        return energy_var(psi, st, b, N)
    print(Lx, Ly, bc, 'shells', K, 'base', energy(np.zeros(K)))
    res = minimize(energy, np.zeros(K), method='Nelder-Mead', options=dict(maxiter=400, xatol=1e-4, fatol=1e-8))
    print('  jastrow', res.fun, np.round(res.x, 3))
