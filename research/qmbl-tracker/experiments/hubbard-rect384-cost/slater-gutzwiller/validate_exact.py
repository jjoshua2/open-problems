#!/usr/bin/env python3
"""Exact-enumeration validation of the Slater-Gutzwiller determinant formula on small clusters.

Sharp test: at U=0 the variational energy of the free determinant (lowest nf orbitals filled)
must equal the analytic free energy to machine precision, validating the fermionic sign
convention and submatrix construction. Then scan g at U=8 to show the sign-structure physics.
"""
import sys
import numpy as np
from itertools import combinations

def lattice_hopping(lx, ly):
    n = lx * ly
    def site(x, y): return (x % lx) * ly + (y % ly)
    h = np.zeros((n, n))
    bonds = []
    for x in range(lx):
        for y in range(ly):
            i = site(x, y)
            for dx, dy in ((1, 0), (0, 1)):
                j = site(x + dx, y + dy)
                h[i, j] = h[j, i] = -1.0
                bonds.append((i, j))
    return h, bonds

def enumerate_sg(lx, ly, nf, U, g):
    """Exact variational energy of det x exp(-g nd) on the lx x ly periodic cluster."""
    n = lx * ly
    h, bonds = lattice_hopping(lx, ly)
    w, v = np.linalg.eigh(h)
    phi = v[:, :nf]
    # all configurations: choose nf sites for up, nf for down
    ups = list(combinations(range(n), nf))
    e_num = 0.0; norm = 0.0
    # hopping term sum over bonds and spins: -t (c+i cj + h.c.) — off-diagonal in occupation basis
    # E = sum_x |psi(x)|^2 e_loc(x) / sum_x |psi(x)|^2 ; e_loc needs ratios psi(x')/psi(x) for hop-connected x'
    for iup, cu in enumerate(ups):
        cu = np.array(cu)
        mu = np.linalg.det(phi[cu])
        occu = np.zeros(n); occu[list(cu)] = 1
        for cdn in ups:
            cdn_a = np.array(cdn)
            md = np.linalg.det(phi[cdn_a])
            occd = np.zeros(n); occd[list(cdn_a)] = 1
            nd = occu * occd
            psi = mu * md * np.exp(-g * nd.sum())
            w2 = psi ** 2
            norm += w2
            # diagonal: U n_d
            e_loc = U * nd.sum()
            # off-diagonal hopping: for each bond, each spin, if electron at one end and other empty
            for (i, j) in bonds:
                for (occ, movo, mmat) in ((occu, occd, mu),):
                    pass
                # up spins
                for (a, b) in ((i, j), (j, i)):
                    if occu[a] == 1 and occu[b] == 0:
                        # hop a->b in up sector: new config, ratio of determinants
                        cu2 = np.sort(np.where(occu==1)[0])
                        pos = list(cu2).index(a)
                        cu2b = cu2.copy(); cu2b[pos] = b; cu2b = np.sort(cu2b)
                        # fermionic sign from reordering: count transpositions
                        lst = list(cu2); lst[pos] = b
                        # compute sign of permutation sorting lst
                        arr = lst.copy()
                        sign = 1
                        for p in range(len(arr)):
                            for q in range(p + 1, len(arr)):
                                if arr[p] > arr[q]: sign = -sign
                        m2 = np.linalg.det(phi[cu2b]) * sign
                        ratio = (m2 * md * np.exp(-g * (nd - occd*(occu*0)).sum() * 0)) # gutzwiller unchanged in nd count? occupancy at a,b for down unchanged; nd changes if down present at a or b
                        # correct gutzwiller factor: nd after hop
                        occu2 = occu.copy(); occu2[a] = 0; occu2[b] = 1
                        nd2 = occu2 * occd
                        psi2 = m2 * md * np.exp(-g * nd2.sum())
                        e_loc += -1.0 * (psi2 / psi)
                    if occd[a] == 1 and occd[b] == 0:
                        cdn2 = np.sort(np.where(occd==1)[0])
                        pos = list(cdn2).index(a)
                        lst = list(cdn2); lst[pos] = a  # placeholder corrected below
                        lst = list(cdn2); lst[pos] = b
                        arr = lst.copy()
                        sign = 1
                        for p in range(len(arr)):
                            for q in range(p + 1, len(arr)):
                                if arr[p] > arr[q]: sign = -sign
                        cdb = np.sort(np.array(lst))
                        m2 = np.linalg.det(phi[cdb]) * sign
                        occd2 = occd.copy(); occd2[a] = 0; occd2[b] = 1
                        nd2 = occu * occd2
                        psi2 = mu * m2 * np.exp(-g * nd2.sum())
                        e_loc += -1.0 * (psi2 / psi)
            e_num += w2 * e_loc
    return e_num / norm / n, 2 * w[:nf].sum() / n

if __name__ == '__main__':
    lx, ly, nf = 3, 3, 2
    e0, efree = enumerate_sg(lx, ly, nf, 0.0, 0.0)
    print(f'{lx}x{ly} nf{nf}+{nf} U=0 g=0: enumerated {e0:.10f} vs analytic free {efree:.10f} diff {abs(e0-efree):.2e}')
    for g in (0.0, 0.5, 1.0, 2.0):
        e8, _ = enumerate_sg(lx, ly, nf, 8.0, g)
        print(f'  U=8 g={g}: E/site {e8:.6f}')
