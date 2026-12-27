import numpy as np, sys
sys.path.insert(0, '../src')
from ed import cluster, hamiltonian
from ansatz import hopping, proj_f, det_amp
from coplanar import *
Lx, Ly, bc = 3, 4, 'P'
co, b = cluster(Lx, Ly, bc); N = 12
st, H = hamiltonian(N, b)
S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
hop = np.real(hopping(co, b, Lx, Ly, bc, 'pi', 1, -1))
z = np.zeros(N)
f = proj_f(hop)[0]
psi = det_amp(f, S, True)
E = lambda p: (np.vdot(p, H @ p) / np.vdot(p, p)).real / N
for delta in [1e-2, 0.1, 0.3]:
  for kind in ['nn', 'onsite']:
    P = np.zeros((N, N))
    if kind == 'onsite':
        P = delta * np.eye(N)
    else:
        for i, j in b:
            P[i, j] += delta; P[j, i] += delta
    h, D = assemble(N, hop, z, z, z, P)
    try:
        F, ev = bdg_F(h, None, None, D)
    except Exception as e:
        print(kind, delta, 'fail', e); continue
    ppf = amp_pf(F, S)
    ok = (np.abs(psi) > 1e-8 * np.abs(psi).max()) & (np.abs(ppf) > 0)
    r = ppf[ok] / psi[ok]
    print(kind, delta, 'E pf %.6f' % E(ppf), 'spread', np.std(r / r[0]), 'gap', np.min(np.abs(ev)))
