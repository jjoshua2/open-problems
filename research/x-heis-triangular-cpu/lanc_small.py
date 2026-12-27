import numpy as np, sys
sys.path.insert(0, 'src')
from ed import cluster, hamiltonian
from ansatz import *
import scipy.sparse.linalg as spla

def lanczos_improve(psi, H, k):
    # orthonormal Krylov basis
    V = []
    q = psi / np.linalg.norm(psi)
    V.append(q)
    for _ in range(k):
        w = H @ V[-1]
        for v in V:
            w = w - v * np.vdot(v, w)
        for v in V:
            w = w - v * np.vdot(v, w)
        nw = np.linalg.norm(w)
        if nw < 1e-12: break
        V.append(w / nw)
    V = np.array(V).T
    T = V.conj().T @ (H @ V)
    e, c = np.linalg.eigh(T)
    return V @ c[:, 0], e[0]

for Lx, Ly, bc in [(3, 4, 'O'), (3, 4, 'P'), (4, 4, 'O'), (4, 4, 'P'), ]:
    co, b = cluster(Lx, Ly, bc); N = Lx * Ly
    st, H = hamiltonian(N, b)
    e0 = spla.eigsh(H, k=1, which='SA', return_eigenvectors=False)[0]
    S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
    print('==', Lx, Ly, bc, 'E0/site %.6f' % (e0 / N), 'dim', len(st))
    best = []
    for gauge in ['pi', '0']:
      for ax in (1, -1):
        for ay in (1, -1):
            h = hopping(co, b, Lx, Ly, bc, gauge, ax, ay)
            f, gap, ev = proj_f(h)
            psi = det_amp(f, S, True)
            if np.abs(psi).max() < 1e-14: continue
            E = np.vdot(psi, H @ psi).real / np.vdot(psi, psi).real / N
            p1, e1 = lanczos_improve(psi.astype(complex), H, 1)
            p2, e2 = lanczos_improve(psi.astype(complex), H, 2)
            best.append((E / 1, gauge, ax, ay, gap, e1 / N, e2 / N))
    for r in sorted(best, key=lambda r: r[0])[:4]:
        print('  E %.6f  gauge %s ax %d ay %d gap %.3f  L1 %.6f  L2 %.6f' % (r[0], r[1], r[2], r[3], r[4], r[5], r[6]))
