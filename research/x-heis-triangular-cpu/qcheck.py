import numpy as np, sys
sys.path.insert(0, 'src')
import pair, second
from ed import cluster, hamiltonian
from ansatz import *
Lx, Ly, bc = 4, 4, 'O'
co, b = cluster(Lx, Ly, bc); N = 16
st, H = hamiltonian(N, b)
S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
f = np.real(proj_f(hopping(co, b, Lx, Ly, bc, 'pi', 1, 1))[0])
psi = det_amp(f, S, True)
w = np.abs(psi)**2
ok = w > 1e-10 * w.max()
Hpsi = H @ psi
H2psi = H @ Hpsi
Q = np.zeros(len(psi), complex); Q[ok] = H2psi[ok] / psi[ok]
EL = np.zeros(len(psi), complex); EL[ok] = Hpsi[ok] / psi[ok]
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
nr = second.near(c, -1)
T = second.table2(c, nr, np.ascontiguousarray(S.astype(np.int32)))
nb = len(b)
Et = T[:, -1, 0]; Wt = T[:, -1, 2]
print('EL diff', np.max(np.abs(Et[ok] - EL[ok].real)))
print('W vs Q-EL^2', np.max(np.abs(Wt[ok] - (Q[ok] - EL[ok]**2).real)))
print('W vs Q', np.max(np.abs(Wt[ok] - Q[ok].real)))
# neighbor W
pos = {int(s): k for k, s in enumerate(st)}
k = np.where(ok)[0][3]
s = S[k]
for bi_, (i, j) in enumerate(b):
    if s[i] == s[j]: continue
    y = s.copy(); y[i] = -y[i]; y[j] = -y[j]
    kk = pos[int(sum((1 << q) for q in range(N) if y[q] > 0))]
    print(bi_, 'nb EL', T[k, bi_, 0], EL[kk].real, 'nb W', T[k, bi_, 2], (Q[kk]-EL[kk]**2).real, 'h', T[k, bi_, 3], 0.5*psi[kk]/psi[k])
    break
