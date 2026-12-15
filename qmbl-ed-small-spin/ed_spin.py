# Copyright 2026 jjoshua2. Licensed under the Apache License, Version 2.0 (SPDX-License-Identifier: Apache-2.0).
"""Exact diagonalisation of small QMBL spin instances with no spatial symmetry imposed.

  python ed_spin.py tfi  --Lx 4 --Ly 4 --bc O --h 1      # TFIsing/square_16_O_1: H = -sum_<ij> Z_i Z_j - h sum_i X_i (Pauli)
  python ed_spin.py heis --Lx 16 --Ly 1 --bc P           # Heisenberg/chain_16_P: H = sum_<ij> S_i.S_j

TFI: the full 2^N space (every symmetry sector at once). Heisenberg: the full S^z = 0 sector, which holds a
component of every SU(2) multiplet, so its lowest eigenvalue is the global ground-state energy.
Sites i = x * Ly + y. Prints the lowest eigenvalues (scipy eigsh, tol 0) and the residual ||H v - E v||.
"""
import argparse, json, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla

ap = argparse.ArgumentParser()
ap.add_argument('model', choices=['tfi', 'heis'])
ap.add_argument('--Lx', type=int, required=True); ap.add_argument('--Ly', type=int, default=1)
ap.add_argument('--bc', default='O', help='O, P, or two letters for x and y (e.g. PO)')
ap.add_argument('--h', type=float, default=0.0); ap.add_argument('--k', type=int, default=4)
ap.add_argument('--out', default=None)
a = ap.parse_args()
Lx, Ly = a.Lx, a.Ly; N = Lx * Ly
bcx, bcy = (a.bc * 2)[:2] if len(a.bc) == 1 else a.bc
bonds = set()
for x in range(Lx):
    for y in range(Ly):
        i = x * Ly + y
        if Lx > 1 and (x + 1 < Lx or bcx == 'P'):
            j = ((x + 1) % Lx) * Ly + y
            if i != j: bonds.add((min(i, j), max(i, j)))
        if Ly > 1 and (y + 1 < Ly or bcy == 'P'):
            j = x * Ly + (y + 1) % Ly
            if i != j: bonds.add((min(i, j), max(i, j)))
bonds = sorted(bonds)
t0 = time.time()
if a.model == 'tfi':
    s = np.arange(1 << N, dtype=np.int64)
    diag = np.zeros(len(s))
    for i, j in bonds:
        diag -= 1.0 - 2.0 * (((s >> i) ^ (s >> j)) & 1)        # -Z_i Z_j
    rows = [s]; cols = [s]; vals = [diag]
    for i in range(N):
        rows.append(s ^ (1 << i)); cols.append(s); vals.append(np.full(len(s), -a.h))
    dim = len(s)
    H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim))
else:
    s = np.array([v for v in range(1 << N) if bin(v).count('1') == N // 2], dtype=np.int64)
    dim = len(s); idx = {int(v): k for k, v in enumerate(s)}
    diag = np.zeros(dim); rows = []; cols = []; vals = []
    ar = np.arange(dim)
    for i, j in bonds:
        anti = (((s >> i) ^ (s >> j)) & 1).astype(bool)
        diag += np.where(anti, -0.25, 0.25)
        t = s[anti] ^ ((1 << i) | (1 << j))
        rows.append(np.array([idx[int(v)] for v in t])); cols.append(ar[anti]); vals.append(np.full(anti.sum(), 0.5))
    rows.append(ar); cols.append(ar); vals.append(diag)
    H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim))
assert abs(H - H.T).max() < 1e-14
w, v = sla.eigsh(H, k=a.k, which='SA', tol=0, v0=np.ones(dim) / np.sqrt(dim) + 1e-3 * np.cos(np.arange(dim)))
o = np.argsort(w); w = w[o]; v = v[:, o]
res = float(np.linalg.norm(H @ v[:, 0] - w[0] * v[:, 0]))
out = dict(model=a.model, Lx=Lx, Ly=Ly, bc=bcx + bcy, h=a.h, N=N, n_bonds=len(bonds), dim=dim,
           E_total=float(w[0]), E_per_site=float(w[0] / N), lowest=[float(x) for x in w], residual=res,
           seconds=time.time() - t0)
print('RESULT', json.dumps(out))
if a.out: json.dump(out, open(a.out + '.json', 'w'), indent=1)
