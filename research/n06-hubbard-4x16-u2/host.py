"""Host states and Metropolis sampling of |psi0|^2 for the 4x16 PO cylinder."""
import numpy as np, math
from hub import bonds, adjacency

def pad_adj(adj):
    m = max(len(a) for a in adj); A = np.full((len(adj), m), 0, np.int64); N = np.zeros(len(adj), np.int64)
    for i, a in enumerate(adj):
        N[i] = len(a); A[i, :len(a)] = a
    return A, N

def kinetic(lx, ly, bc="PO"):
    n = lx * ly; T = np.zeros((n, n))
    for i, j in bonds(lx, ly, bc):
        T[i, j] -= 1; T[j, i] -= 1
    return T

def uhf(lx, ly, nf, U, bc="PO", af_init=0.3, mix=0.3, n_iter=2000, tol=1e-11, seed=0):
    """Unrestricted Hartree-Fock, staggered AF seed. Returns orbitals (up, dn), densities, HF energy."""
    n = lx * ly; T = kinetic(lx, ly, bc)
    x, y = np.divmod(np.arange(n), ly); stag = (-1.0) ** (x + y)
    rng = np.random.default_rng(seed)
    m = af_init * stag + 0.01 * rng.normal(size=n)
    nup = nf / n + 0.5 * m; ndn = nf / n - 0.5 * m
    for it in range(n_iter):
        eu, Vu = np.linalg.eigh(T + np.diag(U * ndn)); ed, Vd = np.linalg.eigh(T + np.diag(U * nup))
        new_up = (Vu[:, :nf] ** 2).sum(1); new_dn = (Vd[:, :nf] ** 2).sum(1)
        diff = max(np.abs(new_up - nup).max(), np.abs(new_dn - ndn).max())
        nup = (1 - mix) * nup + mix * new_up; ndn = (1 - mix) * ndn + mix * new_dn
        if diff < tol: break
    eu, Vu = np.linalg.eigh(T + np.diag(U * ndn)); ed, Vd = np.linalg.eigh(T + np.diag(U * nup))
    # HF energy: sum of orbital energies - U sum nup ndn (double counting)
    E = eu[:nf].sum() + ed[:nf].sum() - U * np.sum(nup * ndn)
    return np.ascontiguousarray(Vu[:, :nf]), np.ascontiguousarray(Vd[:, :nf]), nup, ndn, E, it, diff

def free_orbitals(lx, ly, nf, bc="PO"):
    T = kinetic(lx, ly, bc); e, V = np.linalg.eigh(T)
    return np.ascontiguousarray(V[:, :nf]), np.ascontiguousarray(V[:, :nf]), e
