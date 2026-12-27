import numpy as np, sys
sys.path.insert(0, 'src')
import pair, second
from ed import cluster, hamiltonian
from ansatz import *
from rew import prep, eloc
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
c1 = 0.1
G = 1 + c1 * P['E0']
Phi = psi * G
Hd = H.toarray()
Eld = (Hd @ Phi) / Phi
E, G0 = eloc(P, c1, 0)
w = np.abs(psi)
ok = np.where(w > 1e-6 * w.max())[0]
for k in ok[:6]:
    print(k, 'psi %.3e' % psi[k], 'G %.4f' % G[k], 'mine %.5f' % E[k], 'true %.5f' % Eld[k].real, 'EL %.4f' % P['E0'][k])
# check neighbor G
k = ok[0]
print('diag', P['diag'][k])
E, G0 = eloc(P, 0.1, 0)
w = psi ** 2 * G0 ** 2
print('nonfinite E', (~np.isfinite(E)).sum(), 'nonfinite w', (~np.isfinite(w)).sum(), 'psi zero', (np.abs(psi) < 1e-12 * np.abs(psi).max()).sum())
bad = np.where(~np.isfinite(E) | ~np.isfinite(w) | (np.abs(psi) < 1e-12*np.abs(psi).max()))[0]
print('bad count', len(bad))
for k in bad[:8]:
    print(k, 'psi', psi[k], 'G0', G0[k], 'E', E[k], 'w', w[k], 'true', Eld[k])
# compare where psi not small
ok = np.abs(psi) > 1e-10 * np.abs(psi).max()
print('max diff ok', np.nanmax(np.abs(E[ok] - Eld[ok].real)))
ww = np.where(ok, w, 0)
print('weighted ok', np.sum(ww * np.where(ok, E, 0)) / ww.sum() / N)
