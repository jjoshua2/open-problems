import numpy as np, sys
sys.path.insert(0, 'src')
from ed import cluster, hamiltonian
from ansatz import *

def bdg_pair(H, Del):
    N = len(H)
    M = np.block([[H, Del], [Del.conj().T, -H.conj().T]])
    ev, vec = np.linalg.eigh(M)
    occ = vec[:, :N]
    U = occ[:N]; V = occ[N:]
    # pairing function f = V U^{-1} or variants
    out = []
    for name, f in [('VU', V @ np.linalg.pinv(U)), ('UV', U @ np.linalg.pinv(V))]:
        out.append((name, f))
    return out

for Lx, Ly, bc in [(4, 4, 'O'), (3, 4, 'P')]:
    co, b = cluster(Lx, Ly, bc); N = Lx * Ly
    st, Hm = hamiltonian(N, b)
    S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
    sub = np.array([(x + 2 * y) % 3 for x, y in co])
    print('==', Lx, Ly, bc)
    hpi = hopping(co, b, Lx, Ly, bc, 'pi', 1, -1)
    results = []
    for dphase in ['none', 'sub', 'diff', 'sum2']:
      for delta in [0.0, 0.3, 1.0, 2.0]:
        Del = np.zeros((N, N), complex)
        for i, j in b:
            if dphase == 'none': p = 1
            elif dphase == 'sub': p = np.exp(1j * 2 * np.pi / 3 * sub[i])
            elif dphase == 'diff': p = np.exp(1j * 2 * np.pi / 3 * (sub[i] - sub[j]))
            else: p = np.exp(2j * np.pi / 3 * (sub[i] + sub[j]))
            Del[i, j] += delta * p; Del[j, i] += delta * p
        # symmetrize pairing for singlet: Delta should be symmetric? singlet pairing antisymmetric in spin, symmetric in space if... singlet: Delta_ij = Delta_ji
        Del = 0.5 * (Del + Del.T)
        for nm, f in bdg_pair(hpi.astype(complex), Del):
            for marsh in (True, False):
                psi = det_amp(f, S, marsh)
                if not np.isfinite(psi).all() or np.abs(psi).max() == 0: continue
                E = energy_var(psi, st, b, N)
                results.append((E, dphase, delta, nm, marsh))
    for r in sorted(results, key=lambda r: r[0])[:8]:
        print('  E %.6f phase %s delta %.1f %s marsh %d' % r)
