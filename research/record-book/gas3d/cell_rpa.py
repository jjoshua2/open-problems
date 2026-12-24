"""Random-phase correlation energy of the 3D electron gas worked out in the finite cell itself (periodic cube, closed shells, Gamma point), Ha per electron:

    E_c = 1/2 sum_q int dw/2pi [ln(1 + v P) - v P],   P(q, w) = sum over the pairs k -> k + q out of the Fermi sea of 2 D / (D^2 + w^2),   D = (|k + q|^2 - |k|^2) / 2

With the exact Hartree-Fock energy of the cell it gives the size and shell effects without a fitted number. What it leaves of the exact energy is
    rest(rs) + b(rs) x (kinetic energy of the free electrons in the cell - its infinite-size value) + c(rs) / N .
b is small in the dense gas (.03 at rs 1, .11 at rs 5). In the dilute gas the random-phase energy exaggerates the shell effect and b grows to 1 at rs 100.
method_shares.py uses this to hold the exact energies of cells with different sizes together.

    python3 gas3d/cell_rpa.py     from the folder above: what is left of the exact energies (exact.csv) and of a published series
"""
import os, sys
from functools import lru_cache

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.dirname(HERE)]
from heg import lowest

T_INF = 1.1049503                                             # kinetic energy of the infinite free gas x rs^2
FREQUENCY, WEIGHT = np.polynomial.legendre.leggauss(64)


@lru_cache(None)
def waves(top):
    """one wave vector of every star of the cube up to |n| = top, and the number of its members"""
    g = np.arange(-top, top + 1); n = np.array(np.meshgrid(g, g, g, indexing='ij')).reshape(3, -1).T; n = n[(n ** 2).sum(1) <= top ** 2]
    u, c = np.unique(-np.sort(-np.abs(n), axis=1), axis=0, return_counts=True); return u[1:], c[1:]


def sea(m):
    g = np.arange(-6, 7); n = np.array(np.meshgrid(g, g, g, indexing='ij')).reshape(3, -1).T; k = n[np.argsort((n ** 2).sum(1), kind='stable')[:m]]; top = (k ** 2).sum(1).max()
    assert ((n ** 2).sum(1) <= top).sum() == m, 'open shell'; return k, top


@lru_cache(None)
def rpa(up, down, rs, top=20):
    """for a tuple of rs. Beyond the cutoff the sum over q falls as q^-6 and is done by hand"""
    N = up + down; volume = 4 * np.pi / 3 * N; G2 = (2 * np.pi) ** 2 / volume ** (2 / 3); Q, members = waves(top); q2 = (Q ** 2).sum(1).astype(float); t = .5 * (FREQUENCY + 1)
    s = (q2 + 3 * np.sqrt(q2))[:, None]; w = s * t / (1 - t); dw = s * .5 * WEIGHT / (1 - t) ** 2; P = np.zeros_like(w)      # frequencies and D in units of G2 / 2
    for m in filter(None, (up, down)):
        k, full = sea(m)
        for v in k:
            e = ((Q + v) ** 2).sum(1); D = (e - v @ v) * (e > full) * 1.; P += 2 * D[:, None] / (D[:, None] ** 2 + w ** 2)
    out = []
    for r in rs:
        x = 4 * np.pi * r / (G2 * q2[:, None]) * P * 2 / G2 / volume; y = np.where(x > 1e-4, np.log1p(x) - x, -x * x / 2 + x ** 3 / 3)
        out.append((members @ (y * dw).sum(1) * G2 / (4 * np.pi) - 4 / 3 * r * r * N * N / volume / (G2 ** 1.5 * top ** 3)) / N / r ** 2)
    return np.array(out)


def split(up, down, rs):
    """Hartree-Fock + random-phase energy, and the shell term, for a tuple of rs"""
    r = np.array(rs, float); N = up + down; t, x = lowest('sc', N, up, down); z = (up - down) / N
    return t / r ** 2 + x / r + rpa(up, down, tuple(rs)), (t - T_INF * ((1 + z) ** (5 / 3) + (1 - z) ** (5 / 3)) / 2) / r ** 2


if __name__ == '__main__':
    import csv
    from groups import byid
    from neural import states
    X = {}
    for r in csv.DictReader(open(HERE + '/exact.csv')):
        cell, n, _, up, down, rs = r['instance_id'].split('/')[1].split('_')
        if cell == 'sc': X[int(up), int(down), float(rs)] = float(r['energy']), float(r['sigma'])
    for (cell, rs, phase), (_, e, s) in states().items():
        if phase == 'fluid' and cell.startswith('sc'): X[(*map(int, cell.split('_')[3:]), rs)] = e, s
    print('exact energy - Hartree-Fock - random phase, both in the cell, uHa per electron (error); bulk: infinite gas')
    for z in (0, 1):
        for rs in sorted({k[2] for k in X}):
            L = sorted(k for k in X if k[2] == rs and (k[1] == 0) == z)
            if not L: continue
            print('%s rs %-4g' % (('balanced ', 'all alike')[z], rs), '  '.join('%d: %.0f(%.0f)' % (k[0] + k[1], 1e6 * (X[k][0] - split(*k[:2], (rs,))[0][0]), 1e6 * X[k][1]) for k in L))
    print('plain states of Y. Kwon et al., Phys. Rev. B 58, 6800 (1998): weight b of the shell term, and what b and a constant leave')
    for rs in (1., 5., 10., 20.):
        N = [n for n in (54, 66, 114, 162, 246)]; E = [min(r['E'] for r in byid['HEG3D/sc_%d_P_%d_%d_%g' % (n, n // 2, n // 2, rs)] if r['method'] == 'VMC' and r['ansatz'] == 'SJ' and not r['detail'] and 'Kwon' in str(r['ref'])) / n for n in N]
        f, shell = np.array([[v[0] for v in split(n // 2, n // 2, (rs,))] for n in N]).T; A = np.c_[np.ones(5), shell]; p = np.linalg.lstsq(A, E - f, rcond=None)[0]
        print('rs %-3g b %.2f   %s' % (rs, p[1], '  '.join('%d: %+.0f' % v for v in zip(N, 1e6 * (E - f - A @ p)))))
