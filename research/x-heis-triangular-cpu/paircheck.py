import numpy as np, sys
sys.path.insert(0, 'src')
import pair
from ed import cluster, hamiltonian
from ansatz import *
import scipy.sparse.linalg as spla
Lx, Ly, bc = 4, 4, 'O'
co, b = cluster(Lx, Ly, bc); N = 16
st, H = hamiltonian(N, b)
S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
h = hopping(co, b, Lx, Ly, bc, 'pi', 1, 1)
f, gap, ev = proj_f(h)
f = np.real(f)
for marsh in (False, True):
    psi = det_amp(f, S, marsh)
    E = np.vdot(psi, H @ psi).real / np.vdot(psi, psi).real / N
    print('exact variational marsh', marsh, E)
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
x = S.astype(np.int32)
o, r, e = c.probe(x, pair.HOST)
# weighted energy
w = None
# compute weights from determinants
psi = det_amp(f, S, False)
w = np.abs(psi) ** 2
print('probe weighted E', np.sum(w * o[:, 0]) / np.sum(w) / N)
psi2 = det_amp(f, S, True)
w2 = np.abs(psi2) ** 2
print('probe weighted E (if marsh weights)', np.sum(w2 * o[:, 0]) / np.sum(w2) / N)
print('probe E sample', o[:3, 0])
