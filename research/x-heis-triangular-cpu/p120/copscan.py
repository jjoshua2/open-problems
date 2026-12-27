import numpy as np, sys
sys.path.insert(0, '../src')
from ed import cluster, hamiltonian
from ansatz import hopping
from coplanar import *
import scipy.sparse.linalg as spla

def lanc(psi, H, k, N):
    V = [psi / np.linalg.norm(psi)]
    for _ in range(k):
        w = H @ V[-1]
        for v in V: w = w - v * np.vdot(v, w)
        for v in V: w = w - v * np.vdot(v, w)
        nw = np.linalg.norm(w)
        if nw < 1e-12: break
        V.append(w / nw)
    V = np.array(V).T
    return np.linalg.eigvalsh(V.conj().T @ (H @ V))[0].real / N

if __name__ == "__main__":
 for Lx, Ly, bc in [(3, 4, 'P'), (3, 4, 'O'), (4, 4, 'O')]:
    co, b = cluster(Lx, Ly, bc); N = Lx * Ly
    st, H = hamiltonian(N, b)
    e0 = spla.eigsh(H, k=1, which='SA', return_eigenvectors=False)[0] / N
    S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
    sub = np.array([(x + 2 * y) % 3 for x, y in co])
    hop = np.real(hopping(co, b, Lx, Ly, bc, 'pi', 1, -1 if bc == 'P' else 1))
    print('==', Lx, Ly, bc, 'exact %.6f' % e0, flush=True)
    res = []
    for hmag in [0.0, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0]:
      for delta in [0.05, 0.3, 1.0]:
        ang = 2 * np.pi / 3 * sub
        hx = hmag * np.cos(ang); hy = hmag * np.sin(ang); hz = np.zeros(N)
        P = np.zeros((N, N))
        for i, j in b:
            P[i, j] += delta; P[j, i] += delta
        P += 0.02 * np.eye(N)
        h, D = assemble(N, hop, hx, hy, hz, P)
        try:
            F, ev = bdg_F(h, None, None, D)
        except Exception as e:
            continue
        ppf = amp_pf(F, S)
        nrm = np.vdot(ppf, ppf).real
        if not np.isfinite(nrm) or nrm == 0: continue
        E = (np.vdot(ppf, H @ ppf) / nrm).real / N
        res.append((E, hmag, delta, lanc(ppf, H, 1, N), lanc(ppf, H, 2, N)))
    for r in sorted(res, key=lambda r: r[0])[:6]:
        print('  E %.6f h %.1f delta %.2f L1 %.6f L2 %.6f' % r, flush=True)
