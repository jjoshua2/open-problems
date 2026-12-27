import numpy as np, sys
sys.path.insert(0, '../src')
from ed import cluster, hamiltonian
from ansatz import hopping
from coplanar import *
import scipy.sparse.linalg as spla
from copscan import lanc

Lx, Ly, bc = 4, 4, 'O'
co, b = cluster(Lx, Ly, bc); N = 16
st, H = hamiltonian(N, b)
S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
sub = np.array([(x + 2 * y) % 3 for x, y in co])
hop = np.real(hopping(co, b, Lx, Ly, bc, 'pi', 1, 1))
res = []
for plane in ['xy', 'xz']:
 for hmag in [0.0, 0.4, 0.8, 1.2, 2.0]:
  for delta in [0.1, 0.5]:
   for ptype in ['nn', 'nn120']:
    ang = 2 * np.pi / 3 * sub
    if plane == 'xy':
        hx = hmag * np.cos(ang); hy = hmag * np.sin(ang); hz = np.zeros(N)
    else:
        hx = hmag * np.cos(ang); hz = hmag * np.sin(ang); hy = np.zeros(N)
    P = np.zeros((N, N))
    for i, j in b:
        if ptype == 'nn':
            P[i, j] += delta; P[j, i] += delta
        else:
            ph = np.cos(2 * np.pi / 3 * (sub[i] - sub[j]))
            P[i, j] += delta * ph; P[j, i] += delta * ph
    P += 0.02 * np.eye(N)
    h, D = assemble(N, hop, hx, hy, hz, P)
    try:
        F, ev = bdg_F(h, None, None, D)
    except Exception:
        continue
    ppf = amp_pf(F, S)
    nrm = np.vdot(ppf, ppf).real
    if not np.isfinite(nrm) or nrm == 0: continue
    E = (np.vdot(ppf, H @ ppf) / nrm).real / N
    res.append((E, plane, hmag, delta, ptype, lanc(ppf, H, 1, N), lanc(ppf, H, 2, N)))
for r in sorted(res, key=lambda r: r[0])[:10]:
    print('E %.6f plane %s h %.1f delta %.2f %s L1 %.6f L2 %.6f' % r)
