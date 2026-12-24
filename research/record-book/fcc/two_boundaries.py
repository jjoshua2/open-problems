"""Shell factor of three kinds of state, from one cell under two boundary conditions (two_boundaries.sh).

The electron number is fixed, so no size correction enters: the factor is the energy difference between the two boundary conditions
over the free-electron difference. It is the bare mass over the effective mass if the state is exact. The boundary conditions are
antiperiodic along one axis (100) and along two axes (110)."""
import collections
import glob
import itertools
import os
import re
import sys

import numpy as np

FOLDER = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
FIRST, SECOND = (1, 0, 0), (1, 1, 0)


def free_and_exchange(spins, boundary, m=4):
    """Free-electron kinetic energy and exchange energy per electron at rs 1, Hartree. The Madelung term is the same for all boundaries."""
    k = np.array([[n + t / 2 for n, t in zip(q, boundary)] for q in itertools.product(range(-m, m + 1), repeat=3)])
    k2 = (k**2).sum(1)
    order = np.argsort(k2, kind='stable')
    n = sum(spins)
    length = (4 * np.pi / 3 * n)**(1 / 3)
    kinetic = exchange = 0.0
    for filled in spins:
        if not filled:
            continue
        assert k2[order[filled]] - k2[order[filled - 1]] > 1e-9, 'open shell'
        q = k[order[:filled]] * 2 * np.pi / length
        d2 = ((q[:, None] - q[None])**2).sum(-1)
        np.fill_diagonal(d2, np.inf)
        kinetic += (q**2).sum() / 2
        exchange -= (2 * np.pi / length**3) * (1 / d2).sum()
    return kinetic / n, exchange / n


def read(folder):
    """{(state, spins, rs, boundary): [(energy, error), ...]} in uHa per electron."""
    runs = collections.defaultdict(list)
    for path in sorted(glob.glob(os.path.join(folder, 'out_*_*_*_*_*_*.txt'))):
        kind, up, down, rs, boundary = os.path.basename(path)[4:-4].split('_')[:5]
        text = open(path).read()
        for label, state in (('VMC', 'plain, variational'), ('DMC', 'plain, fixed node')) if kind == 'plain' else (('', 'backflow, variational'),):
            m = re.search(r'%s\s*E/N (\S+) \+- (\S+) uHa' % label, text)
            if m:
                runs[state, (int(up), int(down)), float(rs), boundary].append((float(m[1]), float(m[2])))
    return runs


def mean(runs):
    """Plain mean. The error is the larger of the runs' own errors and their scatter."""
    e, s = np.array(runs).T
    return e.mean(), max(np.sqrt((s**2).sum()) / len(e), e.std(ddof=1) / np.sqrt(len(e)) if len(e) > 3 else 0)


if __name__ == '__main__':
    runs = read(FOLDER)
    for spins, rs in sorted({k[1:3] for k in runs}, key=lambda k: (-k[0][1], k[1])):
        (t1, x1), (t2, x2) = free_and_exchange(spins, FIRST), free_and_exchange(spins, SECOND)
        gap = 1e6 * (t2 - t1) / rs**2
        print('%d+%d electrons, rs %g   free-electron difference %.1f uHa per electron   Hartree-Fock factor %.3f' % (*spins, rs, gap, 1 + rs * (x2 - x1) / (t2 - t1)))
        plain = None
        for state in ('plain, variational', 'backflow, variational', 'plain, fixed node'):
            a, b = runs.get((state, spins, rs, '100')), runs.get((state, spins, rs, '110'))
            if not a or not b:
                continue
            (ea, sa), (eb, sb) = mean(a), mean(b)
            factor, error = (eb - ea) / gap, np.hypot(sa, sb) / gap
            line = '   %-22s E(100) %10.1f(%.1f)  E(110) %10.1f(%.1f)  runs %2d %2d  factor %.3f(%.3f)' % (state, ea, sa, eb, sb, len(a), len(b), factor, error)
            if plain:
                line += '  below plain by %.3f(%.3f)' % (plain[0] - factor, np.hypot(plain[1], error))
            else:
                plain = factor, error
            print(line)
