import numpy as np, sys
sys.path.insert(0, 'src')
import pair
from ed import cluster, hamiltonian
from ansatz import *
Lx, Ly, bc = 4, 4, 'O'
co, b = cluster(Lx, Ly, bc); N = 16
st, H = hamiltonian(N, b)
S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
h = hopping(co, b, Lx, Ly, bc, 'pi', 1, 1)
f = np.real(proj_f(h)[0])
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
o, r, e = c.probe(S.astype(np.int32), pair.HOST)
print(o.shape, r.shape, e.shape)
print(o[:3]); print(e[:5])
for marsh in (False, True):
    psi = det_amp(f, S, marsh)
    w = np.abs(psi) ** 2
    Hp = H @ psi
    el = Hp / psi
    print('marsh', marsh, 'mean el', np.sum(w * el.real) / w.sum() / N, 'probe vs el maxdiff', np.max(np.abs(el.real - o[:, 0])), np.max(np.abs(el.real - e)))
