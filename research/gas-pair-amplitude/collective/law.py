"""One law for the collective changes at all densities and sizes: x_m = a_m + b_m sqrt(rs), fitted to forces and curvatures of many cells at once.

The numbers of the longest wave of each cell are not part of the law: they are free in the fit and stay 0 when the law is applied.

usage: law.py fit folder "cells" law.txt [ridge]                       fits the law and prints for every cell the gain of a law from the cells of other sizes
       law.py test folder "cells" folder2 "cells2" [ridge]              gain of a law from the first cells in the second
       law.py apply lattice N rs theory.txt strong.txt law.txt out.txt  theory state corrected by the law (files of theory/derive.py, see modes.py)
Gains in uHa per electron, negative = lower energy: of the law alone, of the law with the best numbers for the longest wave, of a step with the cell's own numbers (by halves, see step.py)."""
import sys

import numpy as np

from modes import modes
from step import add_curvature, load, move, solve


def form(rs): return np.array([1., rs ** .5])


def read(f): return {w[0]: np.array(w[1:], float) for w in map(str.split, open(f)) if w[0] != '#'}


def at(law, rs): return {n: float(v @ form(rs)) for n, v in law.items()}


def split(d, own=3.):
    """force and curvature on the law's numbers when the numbers of the longest wave follow at their best (own: their ridge, uHa per electron), and what these gain by themselves"""
    f = np.array([n.endswith('first') for n in d['names']])
    K, b = d['K'], d['b']
    names = [n for n, z in zip(d['names'], f) if not z]
    if not f.any():
        return names, b, K, 0.
    Kf = K[np.ix_(f, f)] + np.eye(f.sum()) * own * d['N'] / 1e6
    Z = np.linalg.solve(Kf, K[np.ix_(f, ~f)])
    g = b.mean(0)[f]
    return names, b[:, ~f] - b[:, f] @ Z, K[np.ix_(~f, ~f)] - K[np.ix_(~f, f)] @ Z, -g @ np.linalg.solve(Kf, g)


def fit(cells, names, ridge):
    """rows (a_m, b_m). Every cell counts with uHa per electron divided by (1 + rs) / 2, which follows the size of the correlation energy"""
    m, k = len(names), 2
    H, B = np.eye(m * k) * ridge, np.zeros(m * k)
    for d in cells:
        w = 2e6 / d['N'] / (1 + d['rs'])
        mine, b, K, _ = split(d)
        I = np.array([names.index(n) for n in mine])
        v = form(d['rs'])
        for p in range(k):
            B[I * k + p] += v[p] * b.mean(0) * w
            for q in range(k):
                H[np.ix_(I * k + p, I * k + q)] += v[p] * v[q] * K * w
    return np.linalg.solve(H, B).reshape(m, k)


def gain(d, law):
    """energy change with the law alone, its error, and with the best numbers for the longest wave"""
    x = at(law, d['rs'])
    unit = 1e6 / d['N']
    v = np.array([x.get(n, 0.) for n in d['names']])
    y = d['b'] @ v
    names, b, K, extra = split(d)
    w = np.array([x.get(n, 0.) for n in names])
    return (-2 * y.mean() + v @ d['K'] @ v) * unit, 2 * y.std(ddof=1) / len(y) ** .5 * unit, (-2 * b.mean(0) @ w + w @ K @ w + extra) * unit


def make(cells, ridge):
    names = list(dict.fromkeys(n for d in cells for n in d['names'] if not n.endswith('first')))
    return dict(zip(names, fit(cells, names, ridge)))


def report(cells, laws):
    for d, law in zip(cells, laws):
        print('%-10s law %4.0f(%.0f)  and longest wave %4.0f  own numbers %4.0f' % (d['name'], *gain(d, law), solve(d, 10.)[3]))


if __name__ == '__main__':
    job, *a = sys.argv[1:]
    if job == 'apply':
        lattice, N, rs, theory, strong, law, out = a
        move(theory, modes(lattice, int(N), float(rs), theory, strong), at(read(law), float(rs)), out, ', corrected by a law from other cells')
    elif job == 'test':
        ridge = float(a[4]) if len(a) > 4 else 10.
        cells, tests = [load(a[0], c) for c in a[1].split()], [load(a[2], c) for c in a[3].split()]
        add_curvature(cells + tests)
        law = make(cells, ridge)
        report(tests, [law] * len(tests))
    else:
        folder, cells, out = a[:3]
        ridge = float(a[3]) if len(a) > 3 else 10.
        cells = add_curvature([load(folder, c) for c in cells.split()])
        report(cells, [make([e for e in cells if (e['lattice'], e['N']) != (d['lattice'], d['N'])], ridge) for d in cells])
        law = make(cells, ridge)
        open(out, 'w').write('# x = a + b sqrt(rs): share by which each collective change enters. From ' + ' '.join(d['name'] for d in cells) + '\n' + ''.join('%s %.4f %.4f\n' % (n, *v) for n, v in law.items()))
