"""One law for the collective changes at many densities and sizes: x_m = a_m + b_m sqrt(rs), fitted to forces and curvatures of many cells at once.

usage: law.py fit "force files" law.txt [ridge]            fits the law, prints the gain in every cell with that cell's size left out of the fit (with one size only: half of the walkers left out)
       law.py test "force files" "test files" [ridge]      gain of a law from the first files in the cells of the second
       law.py apply lattice N rs state.txt law.txt out.txt   theory state corrected by the law
Files: patterns without ending, as in step.py. Gains in uHa per electron, negative = lower energy."""
import glob
import sys

import numpy as np

from modes import modes
from step import add_curvature, load, move

FORM = lambda rs: np.array([1., rs ** .5])


def fit(cells, names, ridge, half=None):
    """rows (a_m, b_m). Every cell counts with uHa per electron divided by (1 + rs) / 2, which follows the size of the correlation energy"""
    m, k = len(names), 2
    H, B = np.eye(m * k) * ridge, np.zeros(m * k)
    for d in cells:
        w = 2e6 / d['N'] / (1 + d['rs'])
        I = np.array([names.index(n) for n in d['names']])
        b = (d['b'] if half is None else d['b'][8 * half:8 * half + 8]).mean(0) * w
        v = FORM(d['rs'])
        for p in range(k):
            B[I * k + p] += v[p] * b
            for q in range(k):
                H[np.ix_(I * k + p, I * k + q)] += v[p] * v[q] * d['K'] * w
    return np.linalg.solve(H, B).reshape(m, k)


def gain(d, law, names, half=None):
    x = law[[names.index(n) for n in d['names']]] @ FORM(d['rs'])
    b = d['b'] if half is None else d['b'][8 * half:8 * half + 8]
    y = b @ x
    return (-2 * y.mean() + x @ d['K'] @ x) * 1e6 / d['N'], 2 * y.std(ddof=1) / len(y) ** .5 * 1e6 / d['N']


def read(patterns): return [load(f[:-4]) for p in patterns.split() for f in sorted(glob.glob(p + '.txt'))]


if __name__ == '__main__':
    job, *a = sys.argv[1:]
    if job == 'apply':
        lattice, N, rs, state, law, out = a
        x = {w[0]: float(w[1]) + float(w[2]) * float(rs) ** .5 for w in map(str.split, open(law)) if w[0] != '#'}
        changes = out + '.changes'
        open(changes, 'w').write(''.join('mode %s\n%s\n' % (n, '\n'.join(l)) for n, l in modes(lattice, int(N), float(rs), state)))
        move(state, changes, x, out, ', corrected by the law ' + law)
        sys.exit()
    ridge = float(a[2]) if len(a) > 2 else 30.
    cells = read(a[0])
    tests = read(a[1]) if job == 'test' else []
    add_curvature(cells + tests)
    names = list(dict.fromkeys(n for d in cells + tests for n in d['names']))
    if job == 'test':
        law = fit(cells, names, ridge)
        print('  '.join('%s %.1f(%.1f)' % (d['name'], *gain(d, law, names)) for d in tests))
        sys.exit()
    for d in cells:
        rest = [e for e in cells if (e['lattice'], e['N']) != (d['lattice'], d['N'])]
        if rest:
            g = [gain(d, fit(rest, names, ridge), names)]
        else:
            g = [gain(d, fit(cells, names, ridge, h), names, 1 - h) for h in (0, 1)]
        print('%s %.1f(%.1f)' % (d['name'], np.mean([z[0] for z in g]), g[0][1] / len(g) ** .5), end='  ')
    open(a[1], 'w').write('# x = a + b sqrt(rs): share by which each collective change enters. From ' + ' '.join(d['name'] for d in cells) + '\n' + ''.join('%s %.4f %.4f\n' % (n, *v) for n, v in zip(names, fit(cells, names, ridge))))
    print()
