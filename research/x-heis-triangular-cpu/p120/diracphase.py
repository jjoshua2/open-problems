import numpy as np, sys
sys.path.insert(0, '../src')
from ed import cluster, hamiltonian
from ansatz import hopping, proj_f, det_amp
import scipy.sparse.linalg as spla

def lanc(psi, Hd, k, N):
    V = [psi / np.linalg.norm(psi)]
    for _ in range(k):
        w = Hd @ V[-1]
        for v in V: w = w - v * np.vdot(v, w)
        for v in V: w = w - v * np.vdot(v, w)
        nw = np.linalg.norm(w)
        if nw < 1e-12: break
        V.append(w / nw)
    V = np.array(V).T
    return np.linalg.eigvalsh(V.conj().T @ (Hd @ V))[0].real / N

for Lx, Ly, bc in [(3, 4, 'P'), (3, 4, 'O'), (4, 4, 'O'), (6, 3, 'P')]:
    co, b = cluster(Lx, Ly, bc); N = Lx * Ly
    if N > 18: continue
    st, H = hamiltonian(N, b)
    e0 = spla.eigsh(H, k=1, which='SA', return_eigenvectors=False)[0] / N
    S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
    sub = np.array([(x + 2 * y) % 3 for x, y in co])
    print('==', Lx, Ly, bc, 'N', N, 'exact %.6f' % e0, 'dim', len(st), 'sub', np.bincount(sub))
    best = []
    for gauge in ['pi', '0']:
      for ax in (1, -1):
        for ay in (1, -1):
          f = proj_f(hopping(co, b, Lx, Ly, bc, gauge, ax, ay))[0]
          for marsh in (True, False):
            psi = det_amp(f, S, marsh)
            if np.abs(psi).max() < 1e-14: continue
            for scale in (1, -1):
                ph = np.exp(1j * scale * 2 * np.pi / 3 * (S * sub[None, :]).sum(1) / 2)
                p = psi * ph
                E = (np.vdot(p, H @ p) / np.vdot(p, p)).real / N
                best.append((E, gauge, ax, ay, marsh, scale, lanc(p, H, 1, N), lanc(p, H, 2, N), np.vdot(p, p).real))
    for r in sorted(best, key=lambda r: r[0])[:5]:
        print('  E %.6f gauge %s ax %d ay %d marsh %d phase %d  L1 %.6f L2 %.6f norm %.3e' % r)
print('phase nonzero best per cluster')
