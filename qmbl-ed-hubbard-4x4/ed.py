"""Exact diagonalisation of the 4x4 Hubbard model (QMBL convention), open or periodic.
Psi[a_dn, b_up]; fermion operator order = all down modes (site order) then all up modes (NetKet's).
H Psi = T Psi + Psi T^T + U * popcount(a & b) * Psi."""
import sys, time, json, argparse, itertools
import numpy as np, numba as nb
ap = argparse.ArgumentParser()
ap.add_argument('--lx', type=int, default=4); ap.add_argument('--ly', type=int, default=4)
ap.add_argument('--bc', default='O'); ap.add_argument('--nf', type=int); ap.add_argument('--U', type=float, default=8.)
ap.add_argument('--iters', type=int, default=300); ap.add_argument('--out')
a = ap.parse_args()
lx, ly, N = a.lx, a.ly, a.lx * a.ly
bonds = set()
for x in range(lx):
    for y in range(ly):
        i = x * ly + y
        for dx, dy in ((1, 0), (0, 1)):
            xx, yy = x + dx, y + dy
            if a.bc == 'O' and (xx >= lx or yy >= ly): continue
            j = (xx % lx) * ly + (yy % ly)
            if i != j: bonds.add(tuple(sorted((i, j))))
bonds = sorted(bonds); print('bonds', len(bonds), flush=True)
states = np.array([sum(1 << k for k in c) for c in itertools.combinations(range(N), a.nf)], dtype=np.int64)
M = len(states); index = {int(s): k for k, s in enumerate(states)}
rows, cols, vals = [], [], []
for k, s in enumerate(states):
    s = int(s)
    for i, j in bonds:
        for p, q in ((i, j), (j, i)):  # c+_p c_q
            if (s >> q) & 1 and not (s >> p) & 1:
                lo, hi = min(p, q), max(p, q)
                between = bin(s & (((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1))).count('1')
                s2 = s ^ (1 << q) ^ (1 << p)
                rows.append(k); cols.append(index[s2]); vals.append(-1.0 * (-1) ** between)
import scipy.sparse as sp
T = sp.csr_matrix((vals, (rows, cols)), shape=(M, M)); T.sum_duplicates()
assert abs(T - T.T).max() < 1e-14
indptr, indices, data = T.indptr.astype(np.int64), T.indices.astype(np.int64), T.data
print('M', M, 'nnz', T.nnz, flush=True)
pc = np.array([bin(int(s)).count('1') for s in range(1 << N)], dtype=np.uint8) if N <= 20 else None
D = np.empty((M, M), dtype=np.uint8)
for r in range(M): D[r] = pc[states[r] & states]

@nb.njit(parallel=True, cache=True)
def apply(P, out, indptr, indices, data, D, U):
    M = P.shape[0]
    for r in nb.prange(M):
        for b in range(M):
            acc = U * D[r, b] * P[r, b]
            for k in range(indptr[b], indptr[b + 1]):
                acc += data[k] * P[r, indices[k]]
            out[r, b] = acc
        for k in range(indptr[r], indptr[r + 1]):
            c = indices[k]; d = data[k]
            for b in range(M):
                out[r, b] += d * P[c, b]
# psi = sum_k c_k v_k; Lanczos twice (energy, then vector), 3 big arrays
def lanczos(iters, coeffs=None):
    rng = np.random.default_rng(1234)
    v = rng.standard_normal((M, M))  # generic start, no symmetry imposed
    v /= np.linalg.norm(v)
    vprev = np.zeros_like(v); w = np.empty_like(v)
    alphas, betas = [], []
    psi = np.zeros_like(v) if coeffs is not None else None
    beta = 0.0; t0 = time.time(); Eold = 0
    for it in range(iters if coeffs is None else len(coeffs)):
        if psi is not None: psi += coeffs[it] * v
        apply(v, w, indptr, indices, data, D, a.U)
        al = float(np.vdot(v, w)); alphas.append(al)
        w -= al * v; w -= beta * vprev
        beta = float(np.linalg.norm(w)); betas.append(beta)
        vprev, v, w = v, w, vprev
        v /= beta
        if coeffs is None and it % 10 == 9:
            Tm = np.diag(alphas) + np.diag(betas[:-1], 1) + np.diag(betas[:-1], -1)
            E = np.linalg.eigvalsh(Tm)[0]
            print(it + 1, repr(E), '%.1fs' % (time.time() - t0), flush=True)
            if abs(E - Eold) < 1e-13: break
            Eold = E
    return np.array(alphas), np.array(betas), psi
al, be, _ = lanczos(a.iters)
Tm = np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1)
ev, evec = np.linalg.eigh(Tm); E0 = ev[0]; c = evec[:, 0]
print('E0 Lanczos', repr(E0), 'E/site', repr(E0 / N), flush=True)
_, _, psi = lanczos(0, c)
psi /= np.linalg.norm(psi)
w = np.empty_like(psi); apply(psi, w, indptr, indices, data, D, a.U)
E = float(np.vdot(psi, w)); w -= E * psi; res = float(np.linalg.norm(w))
print('Rayleigh E', repr(E), 'E/site', repr(E / N), 'residual', res, flush=True)
del w
np.save(a.out + '_psi.npy', psi); np.save(a.out + '_states.npy', states)
json.dump(dict(E=E, E_per_site=E / N, residual=res, lanczos_E=float(E0), M=int(M), nf=a.nf, U=a.U, bc=a.bc,
               lx=lx, ly=ly, symmetric_err=float(np.abs(psi - psi.T).max())), open(a.out + '.json', 'w'), indent=1)
print('done', flush=True)
