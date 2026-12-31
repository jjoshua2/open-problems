"""Exact ground state of the 4x4 Hubbard model with 5 + 5 electrons (t = 1), in the space of total momentum 0: 4368 configurations of the up electrons times 273 of the down electrons, one from each class of translations.

    ed.py U [U ...]        writes psi_U.npy, half a minute per U"""
import itertools, sys, time
import numpy as np, scipy.sparse as sp

L, N, n = 4, 16, 5; site = lambda x, y: (x % L) + L * (y % L)
conf = np.array(list(itertools.combinations(range(N), n))); C = len(conf); bits = (1 << conf).sum(1); at = np.full(1 << N, -1); at[bits] = np.arange(C); occ = np.zeros((C, N), int); occ[np.arange(C)[:, None], conf] = 1
def parity(p):                                                                                  # sign that sorts the rows of p
    s = np.ones(len(p))
    for a in range(p.shape[1]):
        for b in range(a): s *= np.where(p[:, b] > p[:, a], -1, 1)
    return s
r, c, v = [], [], []
for s in range(N):
    x, y = s % L, s // L
    for q in (site(x + 1, y), site(x - 1, y), site(x, y + 1), site(x, y - 1)):
        k = np.where((occ[:, s] == 1) & (occ[:, q] == 0))[0]; new = conf[k].copy(); new[new == s] = q; r.append(at[(1 << new).sum(1)]); c.append(k); v.append(-parity(new))
T = sp.csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=(C, C)); assert abs(T - T.T).max() == 0
tr = []
for t in range(N):
    m = np.array([site(s % L + t % L, s // L + t // L) for s in range(N)]); new = m[conf]; tr.append((at[(1 << new).sum(1)], parity(new)))      # config -> image, sign
rep = -np.ones(C, int); via = np.zeros(C, int); reps = []
for b in range(C):
    if rep[b] < 0:
        for t in range(N): rep[tr[t][0][b]] = len(reps); via[tr[t][0][b]] = t
        reps.append(b)
reps = np.array(reps); nr = len(reps); inv = [np.argsort(p) for p, _ in tr]
def full(M):                                                                                     # columns for all B from those of the representatives
    out = np.empty((C, C), M.dtype)
    for t in range(N):
        p, s = tr[t]; out[np.ix_(p, p[reps])] = s[:, None] * M * s[reps][None]
    return out
hop = []                                                                                         # for every representative column: list of (rep', t, sign)
Tc = T.tocsc()
for a, b in enumerate(reps):
    for z in range(Tc.indptr[b], Tc.indptr[b + 1]):
        bb = Tc.indices[z]; t = via[bb]; ra = rep[bb]; hop.append((a, ra, t, Tc.data[z] * tr[t][1][reps[ra]]))
dbl = (occ @ occ[reps].T).astype(float)
def H(M, U):
    out = T @ M + U * dbl * M
    for a, ra, t, s in hop: iv = inv[t]; out[:, a] += s * (tr[t][1] * M[:, ra])[iv]
    return out
xy = np.array([(s % L, s // L) for s in range(N)]); kk = 2 * np.pi / L * np.array([((a + 1) % 4 - 1, (b + 1) % 4 - 1) for b in range(L) for a in range(L)]); eps = -2 * np.cos(kk).sum(1)      # wave numbers -1, 0, 1, 2
sea = np.argsort(eps, kind='stable')[:n]; empty = np.argsort(eps, kind='stable')[n:]; phi = np.exp(1j * xy @ kk.T) / 4
det = lambda cols: np.linalg.det(phi[conf][:, :, cols])                                          # amplitudes of the determinant of these waves on all configurations
def ground(U, steps=70):
    # Lanczos from the Fermi sea with fewer doubly occupied sites, two passes
    f = det(sea); f = (f * np.exp(-1j * np.angle(f[np.abs(f).argmax()]))); M0 = np.outer(f, f[reps]); M0 = (M0 * np.exp(-1j * np.angle(M0.flat[np.abs(M0).argmax()]))).real * np.exp(-.1 * U * dbl); M0 /= np.linalg.norm(M0)
    al, be = [], []; q0, q = 0 * M0, M0; b = 0.
    for _ in range(steps):
        w = H(q, U) - b * q0; a = (w * q).sum(); w -= a * q; al.append(a); b = np.linalg.norm(w); be.append(b); q0, q = q, w / b
    e, z = np.linalg.eigh(np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1)); z = z[:, 0]; q0, q = 0 * M0, M0; b = 0.; psi = 0 * M0
    for s in range(steps): psi += z[s] * q; w = H(q, U) - b * q0 - al[s] * q; b = be[s]; q0, q = q, w / b
    psi /= np.linalg.norm(psi); res = np.linalg.norm(H(psi, U) - e[0] * psi); return e[0], psi, res
if __name__ == '__main__':
    t = time.time(); print('configurations', C, 'representatives', nr, 'hops', len(hop), 'sea', [tuple(np.round(kk[s] / np.pi * 2).astype(int)) for s in sea], '%.1f s' % (time.time() - t), flush=True)
    for U in map(float, sys.argv[1:]): t = time.time(); e, psi, res = ground(U); print('U', U, 'energy %.6f' % e, 'per site %.6f' % (e / N), 'residual %.1e' % res, '%.0f s' % (time.time() - t), flush=True); np.save('psi_%g.npy' % U, psi)
