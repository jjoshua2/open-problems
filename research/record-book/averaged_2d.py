"""The smooth size shift against published 2D energies that are averaged over boundary conditions (averaged_2d.csv, not used in any fit here).

Averaging removes the shell term, so E_N = e_inf + smooth shift + what is left of the kinetic shell term at fixed N. No free number
except e_inf, which every size must give alike. fit() also lets one factor on the shift (and one on the leftover) float, to see how far the data are from theory.
Sources: dn09 = Drummond and Needs, arXiv:1002.2122, Table II. azadi24 = Azadi, Drummond and Vinko, arXiv:2405.00425, supplement, Tables I and II."""
import collections
import csv
from functools import lru_cache

import numpy as np

from heg import cell
from smooth import smooth


@lru_cache(None)
def averaged_kinetic(lattice, n, polarized, grid=48):
    """Mean kinetic energy per electron (rs = 1, Hartree) over all boundary conditions, electron number fixed."""
    a = cell(2, lattice, n)
    b = 2 * np.pi * np.linalg.inv(a).T
    m = int(3 + n ** 0.5)
    g = np.arange(-m, m + 1)
    k0 = np.array(np.meshgrid(g, g, indexing='ij')).reshape(2, -1).T @ b
    k0 = k0[np.argsort((k0 ** 2).sum(1))[:6 * n]]
    t = (np.arange(grid) + .5) / grid - .5
    count = n if polarized else n // 2
    total = 0.
    for x in t:
        shift = np.stack([np.full(grid, x), t], 1) @ b
        q = ((k0[None] + shift[:, None]) ** 2).sum(2)
        total += np.partition(q, count - 1, axis=1)[:, :count].sum()
    return .5 * total / grid ** 2 * (1 if polarized else 2) / n


def rows(path='averaged_2d.csv'):
    d = collections.defaultdict(list)
    for r in csv.DictReader(open(path)):
        d[(r['source'], float(r['z']), r['lattice'], float(r['rs']))].append((int(r['N']), 1e6 * float(r['energy']), 1e6 * float(r['sigma'])))
    return d


DENSITIES = (1., 2., 5., 10., 15., 20., 25., 30., 35., 40., 50., 75.)     # all at once, because the bulk integrals are the slow part


def smooth_shift(z, lattice, rs, n):
    """smooth finite-size shift, uHa per electron"""
    s = smooth(2, lattice, n, z, DENSITIES)
    return 1e6 * (s['dx'] / rs + float(s['dc'][DENSITIES.index(rs)]))


def shifts(z, lattice, rs, n):
    """(smooth shift, leftover kinetic shell term) in uHa per electron"""
    return smooth_shift(z, lattice, rs, n), 1e6 * (averaged_kinetic(lattice, n, z > .5) - (1 + z * z) / 2) / rs ** 2


def fit(source, z, free=('shift',), least_rs=5.):
    """One bulk energy per density for all sizes. free: 'shift' = one factor on the smooth shift, 'left' = one factor on the leftover kinetic term.
    Returns (bulk energies, factors, their errors, misses, chi2, degrees of freedom)."""
    keys = [k for k in sorted(rows()) if k[0] == source and k[1] == z and k[3] >= least_rs]
    rss = sorted({k[3] for k in keys})
    A, y, w = [], [], []
    for k in keys:
        for n, e, sig in rows()[k]:
            s, left = shifts(z, k[2], k[3], n)
            row = [1. * (k[3] == r) for r in rss]
            for name, v in (('shift', s), ('left', left)):
                if name in free:
                    row.append(v)
                else:
                    e -= v
            A.append(row)
            y.append(e)
            w.append(1 / sig)
    A, y, w = np.array(A), np.array(y), np.array(w)
    x = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]
    miss = y - A @ x
    chi, dof, m = float(((miss * w) ** 2).sum()), len(y) - A.shape[1], len(rss)
    err = np.diag(np.linalg.inv((A * w[:, None]).T @ (A * w[:, None]))) ** .5 * max(1., (chi / dof) ** .5)
    return dict(zip(rss, x[:m])), x[m:], err[m:], miss, chi, dof


if __name__ == '__main__':
    for z, name in ((0., 'balanced'), (1., 'all spins alike')):
        for free in ((), ('shift',), ('shift', 'left')):
            bulk, x, err, miss, chi, dof = fit('azadi24', z, free)
            print('azadi24 %-15s' % name, 'free factors:', ', '.join('%s %.2f(%.2f)' % (f, a, b) for f, a, b in zip(free, x, err)) or 'none',
                  '| %d energies, rms miss %.1f, largest %.1f uHa/e, chi2 %.0f of %d' % (len(miss), (miss ** 2).mean() ** .5, abs(miss).max(), chi, dof))
        print('   bulk energies with one factor:', ' '.join('rs %g %.0f' % (r, e) for r, e in fit('azadi24', z)[0].items()), flush=True)
    for (source, z, lattice, rs), v in sorted(rows().items()):
        s = [shifts(z, lattice, rs, n) for n, _, _ in v]
        e = np.array([x[1] - a - b for x, (a, b) in zip(v, s)])
        w = np.array([1 / x[2] ** 2 for x in v])
        raw = np.array([x[1] for x in v])
        print('%-8s z %g rs %-3g' % (source, z, rs), ' '.join('N%d %.1f(%.1f)' % (x[0], q, x[2]) for x, q in zip(v, e)),
              '| e_inf %.1f, scatter %.1f of %.1f before the shift' % ((w * e).sum() / w.sum(), e.std(), raw.std()), '| shift', ' '.join('%.0f%+.0f' % q for q in s), flush=True)
