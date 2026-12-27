import numpy as np, sys
sys.path.insert(0, 'src')
import pair, second
from ed import cluster, hamiltonian
from ansatz import *
from rew import prep, eloc, stats
Lx, Ly, bc = 4, 4, 'O'
co, b = cluster(Lx, Ly, bc); N = 16
st, H = hamiltonian(N, b)
S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
f = np.real(proj_f(hopping(co, b, Lx, Ly, bc, 'pi', 1, 1))[0])
psi = det_amp(f, S, True).real
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
nr = second.near(c, -1)
T = second.table2(c, nr, np.ascontiguousarray(S.astype(np.int32)))
P = prep(T, S, b)
wpsi = psi ** 2
def exact_E(c1, c2):
    G = 1 + c1 * P['E0'] + c2 * P['Q0']
    # nodes: psi=0 but G infinite? skip tiny
    Phi = psi * G
    Phi = np.where(np.isfinite(Phi), Phi, 0)
    return np.vdot(Phi, H @ Phi).real / np.vdot(Phi, Phi).real / N
for c1, c2 in [(0, 0), (0.1, 0), (0.2, 0), (0.3, 0), (0.2, 0.01), (0.3, 0.02)]:
    E, G = eloc(P, c1, c2)
    w = wpsi * G ** 2
    ok = np.isfinite(E) & np.isfinite(w)
    m = np.sum(w[ok] * E[ok]) / np.sum(w[ok]) / N
    print(c1, c2, 'reweight all-configs %.6f' % m, 'exact %.6f' % exact_E(c1, c2), 'bad', (~ok).sum())
