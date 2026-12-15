# Copyright 2026 jjoshua2. Licensed under the Apache License, Version 2.0 (SPDX-License-Identifier: Apache-2.0).
"""Single electron in the Holstein model on a periodic chain of N sites (QMBL Holstein/chain_<N>_P_f1_w<w>_g<g>):

    H = -t sum_i (c+_i c_i+1 + h.c.) + w sum_i b+_i b_i + g sum_i n_i (b+_i + b_i),   t = 1.

Basis: translation-symmetric states |k; m> where m_r is the phonon number r sites from the electron
(r = 0 .. N-1). The basis is generated from |k; 0> by applying the off-diagonal part of H repeatedly
(--gen generations; Bonca, Trugman & Batistic, PRB 60, 1633 (1999)) and optionally limited to a total
phonon number <= --M and to phonons within --R sites of the electron. Every basis state lies in the instance's Hilbert space, so the lowest eigenvalue is a
strict variational upper bound on the exact energy that decreases monotonically as the basis grows, and
converges to it. Prints E0, the basis size and the residual.

    python holstein1.py --N 4 --w 0.5 --g 1 --gen 60 [--M 60] [--k 0]
"""
import argparse, json, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla

ap = argparse.ArgumentParser()
ap.add_argument('--N', type=int, required=True); ap.add_argument('--w', type=float, required=True)
ap.add_argument('--g', type=float, required=True); ap.add_argument('--t', type=float, default=1.0)
ap.add_argument('--gen', type=int, required=True); ap.add_argument('--M', type=int, default=10**9)
ap.add_argument('--R', type=int, default=10**9, help='phonons only within distance R of the electron')
ap.add_argument('--k', type=int, default=0, help='momentum index: k = 2 pi kk / N')
ap.add_argument('--out', default=None)
a = ap.parse_args()
N = a.N; t0 = time.time()
kk = 2 * np.pi * a.k / N

far = [r for r in range(N) if min(r, N - r) > a.R]

def ok(m):
    return all(m[r] == 0 for r in far)

def neighbours(m):
    m1 = m[1:] + m[:1]; m2 = m[-1:] + m[:-1]
    if ok(m1): yield m1, -a.t * np.exp(-1j * kk)      # electron hops j -> j+1
    if ok(m2): yield m2, -a.t * np.exp(1j * kk)       # electron hops j -> j-1
    n0 = m[0]
    if sum(m) < a.M:
        yield (n0 + 1,) + m[1:], a.g * np.sqrt(n0 + 1)
    if n0 > 0:
        yield (n0 - 1,) + m[1:], a.g * np.sqrt(n0)

start = (0,) * N
index = {start: 0}; states = [start]; frontier = [start]
for gen in range(a.gen):
    nxt = []
    for m in frontier:
        for m2, _ in neighbours(m):
            if m2 not in index:
                index[m2] = len(states); states.append(m2); nxt.append(m2)
    frontier = nxt
    if not frontier: break
dim = len(states)
rows = []; cols = []; vals = []
for c, m in enumerate(states):
    rows.append(c); cols.append(c); vals.append(a.w * sum(m))
    for m2, amp in neighbours(m):
        r = index.get(m2)
        if r is not None:
            rows.append(r); cols.append(c); vals.append(amp)
dtype = float if a.k == 0 or 2 * a.k == N else complex
vals = np.array(vals); vals = vals.real if dtype is float else vals
H = sp.csr_matrix((vals.astype(dtype), (rows, cols)), shape=(dim, dim))
herm = abs(H - H.conj().T).max()
if dim < 3:
    w_, v_ = np.linalg.eigh(H.toarray()); w0 = w_[0]; v0 = v_[:, 0]
else:
    w_, v_ = sla.eigsh(H, k=2, which='SA', tol=0); o = np.argsort(w_); w0 = w_[o[0]]; v0 = v_[:, o[0]]
res = float(np.linalg.norm(H @ v0 - w0 * v0))
nph = float(np.sum(np.abs(v0) ** 2 * np.array([sum(m) for m in states])))
out = dict(N=N, w=a.w, g=a.g, t=a.t, k_index=a.k, generations=gen + 1, M=None if a.M >= 10**9 else a.M, R=None if a.R >= 10**9 else a.R,
           basis=dim, E_total=float(w0), E_per_site=float(w0) / N, residual=res, hermiticity=float(herm),
           mean_phonons=nph, seconds=time.time() - t0)
print('RESULT', json.dumps(out), flush=True)
if a.out: json.dump(out, open(a.out + '.json', 'w'), indent=1)
