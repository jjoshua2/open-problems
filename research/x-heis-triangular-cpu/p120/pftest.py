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
h, D = assemble(N, hop, z, z, z, 1e-3 * np.eye(N))
F, ev = bdg_F(h, None, None, D)
print('evals', np.round(ev, 3))
# particle number? check F structure
# compare pf amplitudes with det
psi_pf = amp_pf(F, S)
f = proj_f(hop)[0]
for marsh in (True, False):
    psi = det_amp(f, S, marsh)
    # ratio
    ok = np.abs(psi) > 1e-10 * np.abs(psi).max()
    r = psi_pf[ok] / psi[ok]
    print('marsh', marsh, 'ratio spread', np.max(np.abs(r / r[0] - 1)), 'pf norm', np.linalg.norm(psi_pf))
E = lambda p: (np.vdot(p, H @ p) / np.vdot(p, p)).real / N if np.vdot(p, p).real > 0 else np.nan
print('E pf', E(psi_pf), 'E det marsh', E(det_amp(f, S, True)))
