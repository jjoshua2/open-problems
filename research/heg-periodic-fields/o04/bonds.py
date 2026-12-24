"""O-04 part 3: spatial decay of connected disjoint spin-quadrupole bond correlations.
Bond matrix M_ij as in lowq/order.py:  Q = sum_{i<j} M_ij,  M_ij = sigma_i sigma_j / n * sum_{q in low band, both signs} v_q e^{i q (x_i - x_j)}.
For each configuration and distance bin R (distance between bond midpoints, minimum image):
   S_raw(R)  = sum_{disjoint bond pairs (a,b) in bin} Re[ M_a conj(M_b) ]
   S_conn(R) = S_raw(R) - sum_{disjoint pairs in bin} Re[ m_a conj(m_b) ]   (m = mean bond, plug-in; also split-sample means)
Reported scaled by N: N * sum_R S(R) equals the global disjoint sum D of phase.md (checked)."""
import env, sys, json
from pathlib import Path
import numpy as np
import cell128 as c
from cell128 import *

def setup(n):
    B = fc.B if n == 128 else 2 * np.pi * np.linalg.inv((8 * fc.a).T)
    g, q, v = fc.modes(B)
    v = v * 128 / n
    J = np.flatnonzero(q < 3)
    L = fc.L if n == 128 else 8 * fc.a
    return B, g[J], v[J], L

def bond_matrix(x, B, G, V, n):
    """x (M,n,2) -> M (M,n,n) complex symmetric, zero diagonal (lowq/order.py convention)."""
    sig = np.where(np.arange(n) < n // 2, 1., -1.)
    U = np.exp(1j * np.einsum('mjd,gd->mjg', x, G @ B.T))
    M = (np.einsum('mjg,mkg->mjk', U * V, np.conj(U)) + np.einsum('mjg,mkg->mjk', np.conj(U) * np.conj(V), U)) / n
    M *= (sig[:, None] * sig[None, :])[None]
    idx = np.arange(n); M[:, idx, idx] = 0
    return M

def min_image(d, L):
    f = d @ np.linalg.inv(L)
    f -= np.rint(f)
    return f @ L

def pair_geometry(n, L, nbins, rmax=None):
    """bond list and pair properties, computed from lattice: here geometry depends on configuration; so per config."""
    pass

def disjoint_profile(x, M, L, edges):
    """x (n,2), M (n,n). returns raw sums per bin, and counts."""
    n = len(x)
    iu = np.triu_indices(n, 1)
    Mb = M[iu]                         # (nb,)
    mid = (x[iu[0]] + 0.5 * min_image(x[iu[1]] - x[iu[0]], L))
    nb = len(Mb)
    # pair distances between midpoints
    raw = np.zeros(len(edges) - 1); 
    idx_i = np.repeat(np.arange(nb), nb)
    return Mb, mid, iu

def profile_config(x, M, L, edges, mean_b=None, chunk=1500):
    n = len(x)
    iu = np.triu_indices(n, 1)
    i0, j0 = iu
    Mb = M[iu]
    d = min_image(x[j0] - x[i0], L)
    mid = x[i0] + 0.5 * d
    nb = len(Mb)
    nbin = len(edges) - 1
    raw = np.zeros(nbin); disc = np.zeros(nbin); cnt = np.zeros(nbin)
    for s in range(0, nb, chunk):
        e = min(nb, s + chunk)
        dm = min_image(mid[s:e, None, :] - mid[None, :, :], L)
        dist = np.sqrt((dm ** 2).sum(-1))
        # disjoint mask: bonds share no particle
        a_i = i0[s:e, None]; a_j = j0[s:e, None]; b_i = i0[None, :]; b_j = j0[None, :]
        share = (a_i == b_i) | (a_i == b_j) | (a_j == b_i) | (a_j == b_j)
        prod = np.real(Mb[s:e, None] * np.conj(Mb[None, :]))
        bins = np.searchsorted(edges, dist, side='right') - 1
        ok = (~share) & (bins >= 0) & (bins < nbin)
        np.add.at(raw, bins[ok], prod[ok])
        np.add.at(cnt, bins[ok], 1)
        if mean_b is not None:
            pm = np.real(mean_b[s:e, None] * np.conj(mean_b[None, :]))
            np.add.at(disc, bins[ok], pm[ok])
    # each unordered pair counted twice (both orders), diagonal excluded by share; divide by 2
    return raw / 2, disc / 2, cnt / 2
