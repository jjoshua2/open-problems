"""Amplitudes of all pairs and triples of electrons over the Fermi sea in the exact ground state (4x4 Hubbard cell, 5 + 5 electrons), against the formula made from the exact pairs.

    triples.py U        (after ed.py U)"""
import itertools, sys, time
import numpy as np
from ed import *

U = float(sys.argv[1]); psi = full(np.load('psi_%g.npy' % U)); t0 = time.time(); mode = lambda q: tuple(np.round(q / np.pi * 2).astype(int) % 4); idx = {mode(kk[s]): s for s in range(N)}
sg = [()] + [((i, a),) for i in range(n) for a in range(n, N)]; order = np.concatenate([sea, empty]); db = [((i, a), (j, b)) for i, j in itertools.combinations(range(n), 2) for a, b in itertools.combinations(range(n, N), 2)]
def cols(z):
    c = list(sea)
    for i, a in z: c[i] = order[a]
    return c
S1 = np.array([det(cols(z)) for z in sg]); D1 = np.array([det(cols(z)) for z in db]); print('determinants %.0f s' % (time.time() - t0), flush=True)
A = S1.conj() @ psi; c0 = A[0] @ S1[0].conj(); cS = A @ S1.conj().T / c0; cD = A @ D1.conj().T / c0; e = eps[order]; K = np.array([mode(kk[s]) for s in order])
add = lambda *z: tuple(sum(np.array(q) * s for q, s in z) % 4); pos = {tuple(K[a]): a for a in range(N)}
t2 = {}                                                                                          # up i -> a, down j -> b
for x, z in enumerate(sg[1:], 1):
    for y, w in enumerate(sg[1:], 1):
        (i, a), (j, b) = z[0], w[0]
        if add((K[a], 1), (K[i], -1), (K[b], 1), (K[j], -1)) == (0, 0): t2[i, a, j, b] = cS[x, y]
D2 = {q: e[q[1]] - e[q[0]] + e[q[3]] - e[q[2]] for q in t2}; g = np.array([-(t2[q] * D2[q]).real * N for q in t2]); d2 = np.array([D2[q] for q in t2]); amp = np.array([t2[q].real for q in t2])
print('U', U, 'weight of the sea', abs(c0)**2, 'largest imaginary part', max(abs(z.imag) for z in t2.values()), 'pair amplitudes', len(t2))
for d in np.unique(np.round(d2, 6)): m = abs(d2 - d) < 1e-4; print('  D2 %.0f  -N t2 D2: mean %.3f, spread %.3f (%d)' % (d, g[m].mean(), g[m].std(), m.sum()))
# U_eff and a shift of the energies from the pair amplitudes: -1 / (N t2) = (D2 + s) / U_eff
B = np.column_stack([d2, np.ones(len(d2))]); w = amp**2; cof = np.linalg.lstsq(B * w[:, None], -1 / (N * amp) * w, rcond=None)[0]; ueff, shift = 1 / cof[0], cof[1] / cof[0]; print('fit of the pairs: U_eff %.3f, shift %.3f, relative error %.3f' % (ueff, shift, np.std(-ueff / N / (d2 + shift) / amp - 1)))
rows = []
for x, z in enumerate(sg[1:], 1):
    i, a = z[0]
    for y, ((p1, b1), (p2, b2)) in enumerate(db):
        if add((K[a], 1), (K[i], -1), (K[b1], 1), (K[p1], -1), (K[b2], 1), (K[p2], -1)) != (0, 0): continue
        D3 = e[a] - e[i] + e[b1] + e[b2] - e[p1] - e[p2]; part = hole = 0.
        for sgn, (q1, q2) in ((1, (b1, b2)), (-1, (b2, b1))):
            for (ja, ba), (jb, bb) in (((p1, q1), (p2, q2)), ((p2, q2), (p1, q1))):              # first a, then b: up electron i -> m -> a
                m = pos[add((K[i], 1), (K[ja], 1), (K[ba], -1))]
                if m >= n: part -= sgn / N * t2[i, m, ja, ba]
                else: hole += sgn / N * t2[m, a, jb, bb]
        rows.append((cD[x, y].real, part.real, hole.real, D3, cD[x, y].imag))
R = np.array(rows); y = R[:, 0]; print('triples', len(R), 'weight sum t3^2 %.5f, pairs %.5f, largest imaginary part %.1e' % ((R[:, 0]**2).sum() * 2, (amp**2).sum(), abs(R[:, 4]).max()))
def test(name, f): s = (f @ y) / (f @ f); print('%-58s slope %.3f, correlation %.4f, share explained at strength 1: %.3f' % (name, s, np.corrcoef(f, y)[0, 1], 1 - ((y - f)**2).sum() / (y**2).sum()))
gm = -(amp * d2 * w).sum() / w.sum() * N
test('bare U, energies D3', U * (R[:, 1] + R[:, 2]) / R[:, 3]); test('U_eff of the pairs, energies D3 + 1.5 shift', ueff * (R[:, 1] + R[:, 2]) / (R[:, 3] + 1.5 * shift)); test('mean of -N t2 D2 for U, energies D3', gm * (R[:, 1] + R[:, 2]) / R[:, 3])
