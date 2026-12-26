"""Gutzwiller-projected Hidden Fermion Determinant State (G-HFDS) for QMBL t-J instances.

Conventions follow verifier v1.14.3 qrec_verify/tj.py:
  configuration x: int, shape (..., 2N); x[i] = down occupation of site i, x[N+i] = up occupation.
  H = -sum_<ij> (c+_i c_j + h.c.) + J sum_<ij> (S_i.S_j - n_i n_j/4), no double occupancy.

Ansatz (spin-resolved HFDS, product of an up and a down determinant):
  for each spin s with N_s electrons and N_h hidden fermions, the (N_s+N_h) x (N_s+N_h) matrix
      [ Phi_s(occ_s)      C_s(occ_s) ]
      [ A_s(x)            B_s(x)     ]
  Phi_s[a, mu] = orbital mu of spin s at the a-th occupied site (sites in increasing index),
  C_s[a, nu]   = site-dependent trainable coupling of that site to hidden orbital nu,
  [A_s B_s]    = lower hidden block, output of a compact FFNN of the full configuration x.
  psi(x) = det(M_up) det(M_dn);  psi = 0 on doubly occupied configurations (Gutzwiller projection
  is enforced by the sampler, which never leaves the no-double-occupancy space).
Init: Phi = free-fermion orbitals, C = 0, A = 0, B = I  ->  Gutzwiller-projected Fermi sea.
"""
import json
import os
import sys

import numpy as np

VERIFIER = "/workspace/x_dense_3d_14_38/verifier1143"


def load_instance(name):
    with open(os.path.join(VERIFIER, "instances", "tJ", name + ".json")) as f:
        return json.load(f)


def cluster_and_bonds(inst):
    sys.path.insert(0, VERIFIER)
    from qrec_verify import tj
    cl = tj.cluster(inst)
    p = tj.params(inst)
    return cl, p


def free_orbitals(inst, cl):
    """Real single-particle orbitals of free hopping, shape (N, N), columns ordered by energy.
    Open L x L: product of open-chain sine modes. Periodic: diagonalise the hopping matrix on the
    verifier's bonds and rotate each degenerate eigenspace into a real basis."""
    pos = np.array(cl["pos"])
    n = len(pos)
    h = np.zeros((n, n))
    for i, j, s in cl["nn"]:
        h[i, j] -= s
        h[j, i] -= s
    w, v = np.linalg.eigh(h)
    # realify degenerate groups (eigh already returns real vectors; keep as is)
    return w, v, h


def pick_occupied(w, v, nocc, rng=None, jitter=0.0):
    """Lowest nocc orbitals. Returns (N, nocc)."""
    orb = v[:, :nocc].copy()
    if jitter:
        orb = orb + jitter * rng.standard_normal(orb.shape)
    return orb
