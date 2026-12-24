"""Exact Holstein chain ED in a truncated phonon basis (own code, O-41 prototype).

H = -t sum_<ij>,sigma (c^dag_i c_j + h.c.) + w sum_i b^dag_i b_i
    + g sum_i n_i (b^dag_i + b_i)          [no zero-point term]

Basis: electron occupation (spinless bitmask, or (up, dn) bitmasks) tensor
phonon occupations (m_0..m_{N-1}) with total phonon number <= cap.
Any cap is a subspace, so the lowest eigenvalue is a strict variational
upper bound for the full Holstein Hamiltonian; it decreases with cap.

This is the physics kernel a verifier route needs: the same matrix elements
define the local energy of a state psi(electron config, phonon config)
whose support lies inside the cap.  See SPEC.md for the support gate.
"""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh


def phonon_configs(n_sites: int, cap: int):
    """All occupation tuples with total <= cap."""
    if n_sites == 1:
        for m in range(cap + 1):
            yield (m,)
        return
    for m in range(cap + 1):
        for rest in phonon_configs(n_sites - 1, cap - m):
            yield (m,) + rest


def electron_configs(n_sites: int, n_up: int, n_dn: int | None):
    """Spinless (n_dn None): bitmasks with n_up bits. Spinful: (up, dn) pairs."""
    ups = [sum(1 << i for i in c) for c in itertools.combinations(range(n_sites), n_up)]
    if n_dn is None:
        return [(u,) for u in ups]
    dns = [sum(1 << i for i in c) for c in itertools.combinations(range(n_sites), n_dn)]
    return [(u, d) for u in ups for d in dns]


def _hop_sign(mask: int, i: int, j: int) -> int:
    """Sign of c^dag_j c_i on a bitmask (i occupied, j empty)."""
    lo, hi = min(i, j), max(i, j)
    between = bin(mask & (((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1))).count("1")
    return -1 if between % 2 else 1


def build(n_sites, n_up, n_dn, w, g, cap, t=1.0, boundary="P", U=0.0):
    """Sparse Hamiltonian in the truncated basis. Returns (H, basis)."""
    elec = electron_configs(n_sites, n_up, n_dn)
    phon = list(phonon_configs(n_sites, cap))
    e_index = {e: k for k, e in enumerate(elec)}
    p_index = {p: k for k, p in enumerate(phon)}
    bonds = [(i, i + 1) for i in range(n_sites - 1)]
    if boundary == "P" and n_sites > 2:
        bonds.append((n_sites - 1, 0))
    rows, cols, vals = [], [], []

    def add(r, c, v):
        rows.append(r); cols.append(c); vals.append(v)

    for ei, e in enumerate(elec):
        masks = e if n_dn is not None else (e[0],)
        occ = [sum((m >> i) & 1 for m in masks) for i in range(n_sites)]
        for pi, p in enumerate(phon):
            col = ei * len(phon) + pi
            diag = w * sum(p) + (U * sum(1 for i in range(n_sites)
                                           if n_dn is not None and occ[i] == 2))
            add(col, col, diag)
            # phonon raising/lowering from g n_i (b + b^dag)
            for i in range(n_sites):
                if occ[i] == 0 or g == 0:
                    continue
                if p[i] > 0:
                    q = list(p); q[i] -= 1
                    add(ei * len(phon) + p_index[tuple(q)], col,
                        g * occ[i] * math.sqrt(p[i]))
                if sum(p) < cap:
                    q = list(p); q[i] += 1
                    add(ei * len(phon) + p_index[tuple(q)], col,
                        g * occ[i] * math.sqrt(p[i] + 1))
            # electron hopping
            if t == 0:
                continue
            for s, mask in enumerate(masks):
                for i, j in bonds:
                    for a, b in ((i, j), (j, i)):
                        if (mask >> a) & 1 and not (mask >> b) & 1:
                            new = mask ^ (1 << a) ^ (1 << b)
                            e2 = list(e); e2[s] = new
                            add(e_index[tuple(e2)] * len(phon) + pi, col,
                                -t * _hop_sign(mask, a, b))
    dim = len(elec) * len(phon)
    H = sparse.csr_matrix((vals, (rows, cols)), shape=(dim, dim))
    return H, (elec, phon)


def ground_energy(n_sites, n_up, n_dn, w, g, cap, **kw):
    H, basis = build(n_sites, n_up, n_dn, w, g, cap, **kw)
    if H.shape[0] <= 4000:
        ev = np.linalg.eigvalsh(H.toarray())
        return float(ev[0]), H.shape[0]
    ev = eigsh(H, k=1, which="SA", return_eigenvectors=False, tol=1e-11, maxiter=5000)
    return float(ev[0]), H.shape[0]


if __name__ == "__main__":
    cases = [
        # label, args, reference
        ("spinless 1e N=4 P w=0.5 g=1 (library checked -2.8343490235198)",
         dict(n_sites=4, n_up=1, n_dn=None, w=0.5, g=1.0), [6, 9, 12, 15]),
        ("spinless 1e N=6 P w=1 g=1 (listed variational -2.47142)",
         dict(n_sites=6, n_up=1, n_dn=None, w=1.0, g=1.0), [6, 9, 12]),
        ("spinful 2+2 N=4 P w=4 g=2 (listed projected -10.293(2))",
         dict(n_sites=4, n_up=2, n_dn=2, w=4.0, g=2.0), [6, 9, 12, 15]),
        ("t=0 check spinless 1e N=4 w=4 g=4 (exact -g^2/w = -4)",
         dict(n_sites=4, n_up=1, n_dn=None, w=4.0, g=4.0, t=0.0), [4, 8, 12, 16]),
        ("g=0 check spinless 1e N=6 P (exact -2t = -2)",
         dict(n_sites=6, n_up=1, n_dn=None, w=1.0, g=0.0), [0, 2]),
    ]
    for label, args, caps in cases:
        print(label)
        prev = None
        for cap in caps:
            e, dim = ground_energy(cap=cap, **args)
            d = "" if prev is None else f"  delta={e-prev:+.3e}"
            print(f"  cap={cap:2d} dim={dim:7d} E={e:.12f}{d}")
            prev = e
