import numpy as np, sys
sys.path.insert(0, 'src')
import pair
from ed import cluster, hamiltonian
from ansatz import *
import scipy.sparse.linalg as spla

def best_poly(psi, EL, H, N, order):
    cols = [psi * EL ** p for p in range(order + 1)]
    A = np.array(cols).T
    # generalized eigenproblem A^dag H A c = e A^dag A c
    S = A.conj().T @ A
    Hm = A.conj().T @ (H @ A)
    # regularize
    from scipy.linalg import eigh
    try:
        e, c = eigh(Hm, S)
    except Exception as ex:
        return None
    return e[0].real / N

def krylov(psi, H, k, N):
    V = [psi / np.linalg.norm(psi)]
    for _ in range(k):
        w = H @ V[-1]
        for v in V: w = w - v * np.vdot(v, w)
        nw = np.linalg.norm(w)
        if nw < 1e-12: break
        V.append(w / nw)
    V = np.array(V).T
    e = np.linalg.eigvalsh(V.conj().T @ (H @ V))
    return e[0] / N

for Lx, Ly, bc in [(3,4,'O'), (4,4,'O'), (4,4,'P'), (3,4,'P')]:
    co, b = cluster(Lx, Ly, bc); N = Lx*Ly
    st, H = hamiltonian(N, b)
    e0 = spla.eigsh(H, k=1, which='SA', return_eigenvectors=False)[0] / N
    S_ = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
    best = None
    for ax, ay in [(1,1),(1,-1),(-1,1),(-1,-1)]:
        f = np.real(proj_f(hopping(co, b, Lx, Ly, bc, 'pi', ax, ay))[0])
        psi = det_amp(f, S_, True)
        c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
        o, r, e = c.probe(S_.astype(np.int32), pair.HOST)
        EL = o[:, 2].astype(complex)
        w = np.abs(psi)**2
        ok = w > 1e-14 * w.max()
        # nodes: psi=0, EL undefined; H psi may be nonzero. set EL*psi = H psi exactly
        Hpsi = H @ psi
        ELp = np.zeros(len(psi), complex)
        ELp[ok] = Hpsi[ok] / psi[ok]
        base = np.vdot(psi, Hpsi).real / w.sum() / N
        p1 = best_poly(psi, ELp, H, N, 1)
        p2 = best_poly(psi, ELp, H, N, 2)
        k1 = krylov(psi.astype(complex), H, 1, N)
        k2 = krylov(psi.astype(complex), H, 2, N)
        rec = (base, p1, p2, k1, k2, ax, ay)
        if best is None or base < best[0]: best = rec
    print(f'{Lx}x{Ly}{bc} E0 {e0:.6f} best Dirac {best[0]:.6f} poly1 {best[1]:.6f} poly2 {best[2]:.6f} Lan1 {best[3]:.6f} Lan2 {best[4]:.6f} ax {best[5]} ay {best[6]}')
