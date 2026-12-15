# Copyright 2026 jjoshua2. Licensed under the Apache License, Version 2.0 (SPDX-License-Identifier: Apache-2.0).
"""Spin-1/2 electrons in the Holstein (or Hubbard-Holstein) model on a chain, by ED with a total-phonon cutoff:

    H = -t sum_<ij>,s (c+_is c_js + h.c.) + U sum_i n_iu n_id + w sum_i b+_i b_i + g sum_i n_i (b+_i + b_i),  t = 1

Basis: all electron configurations with N_up, N_dn fixed (no spatial symmetry), times all phonon
configurations with total phonon number <= M. This is a subspace of the instance's Hilbert space, so the
lowest eigenvalue is a strict variational upper bound that decreases with M and converges to the exact energy.
Electron order: all up orbitals, then all down orbitals; sites 0..N-1 along the chain (periodic bond N-1 -> 0
carries the Jordan-Wigner sign (-1)^(N_s - 1)).

    python holstein_e.py --N 4 --bc P --nup 2 --ndn 2 --w 4 --g 2 --M 24
"""
import argparse, json, time, itertools
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla

ap = argparse.ArgumentParser()
ap.add_argument('--N', type=int, required=True); ap.add_argument('--bc', default='P')
ap.add_argument('--nup', type=int, required=True); ap.add_argument('--ndn', type=int, required=True)
ap.add_argument('--U', type=float, default=0.0); ap.add_argument('--w', type=float, required=True)
ap.add_argument('--g', type=float, required=True); ap.add_argument('--M', type=int, required=True)
ap.add_argument('--out', default=None)
a = ap.parse_args(); N = a.N; t0 = time.time()

def species(n):
    confs = [sum(1 << i for i in c) for c in itertools.combinations(range(N), n)]
    idx = {c: k for k, c in enumerate(confs)}
    r = []; c_ = []; v = []
    bonds = [(i, i + 1) for i in range(N - 1)] + ([(N - 1, 0)] if a.bc == 'P' and N > 2 else [])
    for k, s in enumerate(confs):
        for i, j in bonds:
            for p, q in ((i, j), (j, i)):            # c+_p c_q
                if (s >> q) & 1 and not (s >> p) & 1:
                    lo, hi = min(p, q), max(p, q)
                    between = bin(s & (((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1))).count('1')
                    r.append(idx[s ^ (1 << p) ^ (1 << q)]); c_.append(k); v.append(-1.0 * (-1) ** between)
    T = sp.csr_matrix((v, (r, c_)), shape=(len(confs),) * 2)
    occ = np.array([[(s >> i) & 1 for i in range(N)] for s in confs], dtype=float)
    return confs, T, occ

cu, Tu, ou = species(a.nup); cd, Td, od = species(a.ndn)
nu, nd = len(cu), len(cd); ne = nu * nd
Hel = sp.kron(Tu, sp.identity(nd)) + sp.kron(sp.identity(nu), Td)
occ = (ou[:, None, :] + od[None, :, :]).reshape(ne, N)                 # n_i per electron state
dbl = (ou[:, None, :] * od[None, :, :]).reshape(ne, N).sum(1)
Hel = Hel + sp.diags(a.U * dbl)

ph = [c for c in itertools.product(range(a.M + 1), repeat=N) if sum(c) <= a.M] if N <= 6 else None
if ph is None:
    def gen(n, m):
        if n == 0: yield (); return
        for k in range(m + 1):
            for rest in gen(n - 1, m - k): yield (k,) + rest
    ph = list(gen(N, a.M))
pidx = {c: k for k, c in enumerate(ph)}; P = len(ph)
nph = np.array([sum(c) for c in ph], dtype=float)
X = []
for i in range(N):
    r = []; c_ = []; v = []
    for k, c in enumerate(ph):
        if sum(c) < a.M:
            c2 = c[:i] + (c[i] + 1,) + c[i + 1:]
            r.append(pidx[c2]); c_.append(k); v.append(np.sqrt(c[i] + 1))
    B = sp.csr_matrix((v, (r, c_)), shape=(P, P)); X.append(B + B.T)
H = sp.kron(Hel, sp.identity(P), format='csr') + sp.kron(sp.identity(ne), sp.diags(a.w * nph), format='csr')
for i in range(N):
    H = H + a.g * sp.kron(sp.diags(occ[:, i]), X[i], format='csr')
H = H.tocsr()
herm = abs(H - H.T).max()
w_, v_ = sla.eigsh(H, k=2, which='SA', tol=0)
o = np.argsort(w_); w0 = w_[o[0]]; v0 = v_[:, o[0]]
res = float(np.linalg.norm(H @ v0 - w0 * v0))
out = dict(N=N, bc=a.bc, N_up=a.nup, N_dn=a.ndn, U=a.U, w=a.w, g=a.g, M=a.M, dim=H.shape[0],
           E_total=float(w0), E_per_site=float(w0) / N, second=float(w_[o[1]]), residual=res, hermiticity=float(herm),
           seconds=time.time() - t0)
print('RESULT', json.dumps(out), flush=True)
if a.out: json.dump(out, open(a.out + '.json', 'w'), indent=1)
