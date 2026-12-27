import numpy as np, sys
sys.path.insert(0, 'src')
from ed import cluster, hamiltonian
from ansatz import *
from scipy.optimize import minimize

Lx, Ly, bc = 4, 4, 'O'
co, b = cluster(Lx, Ly, bc); N = 16
st, H = hamiltonian(N, b)
Hd = H.toarray()
S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
ups = [np.where(s > 0)[0] for s in S]
dns = [np.where(s < 0)[0] for s in S]
marshall = np.array([(-1) ** int(u.sum()) for u in ups])

def amp(f):
    out = np.empty(len(S))
    for k in range(len(S)):
        out[k] = np.linalg.det(f[np.ix_(ups[k], dns[k])])
    return out * marshall

def E(f):
    psi = amp(f)
    return float(psi @ (Hd @ psi) / (psi @ psi) / N)

f0 = np.real(proj_f(hopping(co, b, Lx, Ly, bc, 'pi', 1, 1))[0])
print('dirac', E(f0))
rng = np.random.default_rng(1)

def obj(v):
    f = v.reshape(N, N)
    return E(f)

# optimize all entries, few iterations
v = f0.ravel() + 0.01 * rng.standard_normal(N * N)
res = minimize(obj, v, method='L-BFGS-B', options=dict(maxiter=80, ftol=1e-12))
print('optimized unrestricted', res.fun, 'nit', res.nit)
fopt = res.x.reshape(N, N)
psi = amp(fopt)
Hpsi = Hd @ psi
# lanczos
A = np.stack([psi, Hpsi, Hd @ Hpsi], 1)
Sm = A.T @ A; Hm = A.T @ (Hd @ A)
e = np.linalg.eigvals(np.linalg.solve(Sm + 1e-12*np.eye(3), Hm))
print('lanczos spectrum', np.sort(e.real) / N)
np.save('src/fopt_4x4O.npy', fopt)
