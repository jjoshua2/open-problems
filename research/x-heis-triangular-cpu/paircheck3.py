import numpy as np, sys
sys.path.insert(0, 'src')
import pair
from ed import cluster, hamiltonian
from ansatz import *
for Lx, Ly, bc in [(4,4,'O'), (3,4,'P')]:
  co, b = cluster(Lx, Ly, bc); N = Lx*Ly
  st, H = hamiltonian(N, b)
  S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
  for ax, ay in [(1,1),(1,-1),(-1,1),(-1,-1)]:
    h = hopping(co, b, Lx, Ly, bc, 'pi', ax, ay)
    f = np.real(proj_f(h)[0])
    c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
    o, r, e = c.probe(S.astype(np.int32), pair.HOST)
    out = []
    for marsh in (False, True):
        psi = det_amp(f, S, marsh)
        w = np.abs(psi) ** 2
        ok = w > 1e-12 * w.max()
        el = np.zeros(len(psi)); el[ok] = ((H @ psi)[ok] / psi[ok]).real
        d = np.max(np.abs(el[ok] - o[ok, 0]))
        out.append((marsh, np.sum(w * el) / w.sum() / N, d, (~ok).sum()))
    print(Lx, Ly, bc, ax, ay, out)
