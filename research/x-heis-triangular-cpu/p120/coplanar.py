import numpy as np, sys
sys.path.insert(0, '../src')
from ed import cluster, hamiltonian
from ansatz import hopping, proj_f, det_amp
from pf import pfaffian
import scipy.sparse.linalg as spla

def bdg_F(h_upup, h_dndn, h_updn, D_updn, D_upup=None, D_dndn=None):
    """General BdG. Orbital index a = site*2+spin, spin 0 up, 1 down. h is 2N x 2N hermitian hopping+field.
    D is 2N x 2N pairing, must be antisymmetric.
    Returns pair amplitude matrix F such that state ~ exp(1/2 sum F_ab c†_a c†_b)|0>."""
    M2 = h_upup
    n = M2.shape[0]
    M = np.block([[M2, D_updn], [-D_updn.conj(), -M2.conj()]])
    # check herm
    ev, vec = np.linalg.eigh(M)
    # occupied: negative eigenvalues
    occ = vec[:, ev < -1e-10]
    if occ.shape[1] != n:
        # degenerate zero modes
        occ = vec[:, :n]
    U = occ[:n]; V = occ[n:]
    # F = V* U^{-1}? convention check later
    F = np.linalg.solve(U.T, V.T).T
    return F, ev

def assemble(N, hop, hx, hy, hz, pair_singlet):
    """hop: N x N spin-independent hopping. fields arrays length N. pair_singlet: N x N symmetric."""
    m = 2 * N
    h = np.zeros((m, m), complex)
    D = np.zeros((m, m), complex)
    def ix(i, s): return 2 * i + s
    for i in range(N):
        for j in range(N):
            if hop[i, j] != 0:
                h[ix(i, 0), ix(j, 0)] += hop[i, j]
                h[ix(i, 1), ix(j, 1)] += hop[i, j]
        # fields: - hvec . S, S = sigma/2. Use -h
        h[ix(i, 0), ix(i, 0)] += -0.5 * hz[i]
        h[ix(i, 1), ix(i, 1)] += 0.5 * hz[i]
        h[ix(i, 0), ix(i, 1)] += -0.5 * (hx[i] - 1j * hy[i])
        h[ix(i, 1), ix(i, 0)] += -0.5 * (hx[i] + 1j * hy[i])
    # singlet pairing: Delta_ij (c_iup c_jdn - c_idn c_jup) ... standard
    # Hamiltonian pairing term (1/2) sum_ab D_ab c_a c_b + h.c.
    # singlet: sum_{ij} pair_singlet_ij c_i,dn c_j,up ? We'll set and test.
    for i in range(N):
        for j in range(N):
            p = pair_singlet[i, j]
            if p == 0: continue
            D[ix(i, 0), ix(j, 1)] += p
            D[ix(j, 1), ix(i, 0)] -= p
    return h, D

def amp_pf(F, S, order='updn'):
    N = S.shape[1]
    out = np.zeros(len(S), complex)
    for k, s in enumerate(S):
        orbs = []
        for i in range(N):
            spin = 0 if s[i] > 0 else 1
            orbs.append(2 * i + spin)
        sub = F[np.ix_(orbs, orbs)]
        out[k] = pfaffian(sub)
    return out
