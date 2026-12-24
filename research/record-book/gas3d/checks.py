"""Checks of the programs in this folder; their output is kept in runs/checks.txt. Build fci, ccdt and walk first, each with
g++ -O3 -march=native -ffast-math -fopenmp -o NAME gas3d/NAME.cpp, and give the folder of the programs as the last argument.

    python3 gas3d/checks.py small BIN            plain enumeration of all states against fci (7 electrons, 19 plane waves) and ccdt (3 and 4 electrons, shifted boundaries)
    python3 gas3d/checks.py average 15 0.5 BIN   coupled cluster averaged over boundary conditions, to compare with arXiv:1804.04938 (15 or 19 electrons, spins alike)
"""
import itertools, math, re, subprocess, sys
from fractions import Fraction

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

# weights and shifted boundaries of arXiv:1804.04938, one for each region in which the same plane waves are filled
SHIFTS = {15: '13/252 0.1513 0.1036 0.0499, 1/28 0.2411 0.0491 0.0179, 4/21 0.3452 0.1845 0.1533, 7/72 0.2798 0.2485 0.1488, 5/8 0.4250 0.2937 0.1250',
          19: '1/40 0.1188 0.0562 0.0250, 11/360 0.1680 0.1055 0.0553, 1/7 0.2606 0.1728 0.0558, 83/2520 0.3354 0.1143 0.0497, 19/105 0.3392 0.2646 0.2079, '
              '4/55 0.3856 0.3391 0.1614, 205/5544 0.3920 0.2406 0.0216, 1/56 0.3705 0.0491 0.0179, 146/693 0.4487 0.2780 0.1765, 43/504 0.4479 0.1271 0.0540, '
              '19/792 0.4098 0.3794 0.1298, 17/396 0.4711 0.3528 0.1290, 7/72 0.4658 0.4211 0.1250'}
PUBLISHED = {(15, .5): -13.5203, (15, 1.): -12.6926, (19, .5): -15.404, (19, 1.): -14.313}     # correlation energy per electron, mHa


def everything(n, rs, cut, shift=(0, 0, 0)):
    """lowest energy per electron of n equal spins in the plane waves |k + shift|^2 <= cut, above the determinant of the lowest n: all states of the same momentum"""
    s = np.array(shift, float); r = int(cut ** .5) + 1
    k = np.array(sorted(itertools.product(range(-r, r + 1), repeat=3), key=lambda q: (round(((q + s) ** 2).sum(), 9), q))); e = ((k + s) ** 2).sum(1); k, e = k[e <= cut + 1e-9], e[e <= cut + 1e-9]
    G = 2 * math.pi / (4 * math.pi / 3 * n) ** (1 / 3); c = 4 * math.pi / (4 * math.pi / 3 * n) / G ** 2 / rs; at = {tuple(q): i for i, q in enumerate(k)}
    states = {d: i for i, d in enumerate(d for d in itertools.combinations(range(len(k)), n) if (k[list(d)].sum(0) == k[:n].sum(0)).all())}
    v = [[0. if a == b else c / ((k[a] - k[b]) ** 2).sum() for b in range(len(k))] for a in range(len(k))]; row, col, val = [], [], []
    for d, i in states.items():
        row.append(i); col.append(i); val.append(.5 * G * G * e[list(d)].sum() / rs ** 2 - sum(v[a][b] for a, b in itertools.combinations(d, 2)))
        for p, q in itertools.combinations(range(n), 2):
            for a in set(range(len(k))) - set(d):
                b = at.get(tuple(k[d[p]] + k[d[q]] - k[a]), -1)
                if b <= a or b in d: continue
                t = list(d); t[p], t[q] = a, b; sign = (-1) ** sum(x > y for x, y in itertools.combinations(t, 2))
                row.append(states[tuple(sorted(t))]); col.append(i); val.append(sign * (v[a][d[p]] - v[a][d[q]]))
    H = csr_matrix((val, (row, col)), shape=(len(states),) * 2)
    return len(k), len(states), (eigsh(H, k=1, which='SA')[0][0] - H[0, 0]) / n


def coupled(BIN, n, rs, cut, shift=(0, 0, 0)):
    o = subprocess.run([BIN + '/ccdt', str(n), '0', str(rs), str(cut), '1', '0', *map(str, shift)], capture_output=True, text=True).stdout
    return [float(x) for x in re.search(r'M (\d+) HF (\S+) MP2 \S+ CCD (\S+) T (\S+)', o).groups()]          # plane waves, Hartree-Fock, doubles, triples


def small(BIN):
    for rs in (1, 10):
        m, states, e = everything(7, rs, 2); o = subprocess.run([BIN + '/fci', '2', '1e-10', str(rs)], capture_output=True, text=True).stdout
        print('7 electrons, %d plane waves, %d states, rs %g: enumeration %.9f, fci.cpp %.9f' % (m, states, rs, e + coupled(BIN, 7, rs, 2)[1], float(re.search(r'E/N (\S+)', o)[1])))
    for n, shift in ((3, (.4171, .2540, .0893)), (4, (.45, .4, .05))):
        for rs in (.1, .5, 2):
            m, states, e = everything(n, rs, 5, shift); _, _, d, t = coupled(BIN, n, rs, 5, shift)
            print('%d electrons, shifted, %d plane waves, %d states, rs %g: exact %.9f, doubles %.9f, (exact - doubles) / triples %.3f' % (n, m, states, rs, e, d, (e - d) / t))


def average(BIN, n, rs, cuts=(14, 20, 26, 32)):
    d = t = 0
    for q in SHIFTS[n].split(','):
        w, *shift = q.split(); x = np.array([coupled(BIN, n, rs, c, shift) for c in cuts]); X = np.stack([np.ones(len(cuts)), x[:, 0] ** (-5 / 3)], 1) * x[:, :1]
        a, b = (np.linalg.lstsq(X, x[:, k] * x[:, 0], rcond=None)[0][0] for k in (2, 3)); d += float(Fraction(w)) * a; t += float(Fraction(w)) * b
    print('%d electrons, rs %g, mean over boundaries: doubles %.4f, triples %.4f, exact by calibrated triples %.4f; published %.4f mHa' % (n, rs, 1e3 * d, 1e3 * t, 1e3 * (d + t / (1 + .080 * rs ** .84)), PUBLISHED[n, rs]))


if __name__ == '__main__':
    small(sys.argv[2]) if sys.argv[1] == 'small' else average(sys.argv[-1], int(sys.argv[2]), float(sys.argv[3]))
