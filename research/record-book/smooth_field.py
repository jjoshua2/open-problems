"""How far can the smooth 2D size shift of smooth.py be trusted? The same shift with correlation beyond the random phase approximation, and no fitted number.

The response gets a local field: chi = P / (1 + W P), W = r v_q + F(r), with P the free-electron response and energies at coupling r from 0 to rs.
F comes from the exact third moment of S(q, omega) at small q: the mean of omega^2 there is 2 pi n q + q^2 (3 t + 5/8 v) in 2D, where t and v are the
kinetic and potential energy per electron, which the bulk energy e(rs) fixes through the virial theorem. The random phase approximation keeps 3 t0 only.
At larger q the field G = -F / (r v_q) is bent over so that it never passes 1. Scaling F by 3 to 4 makes the bulk correlation energy right as well,
so the run compares three strengths: 0 (random phase), 1 (exact at small q) and 3.
"""
from functools import lru_cache
from math import pi, sqrt

import numpy as np
from scipy.interpolate import CubicSpline

from heg import cell, madelung
from heg_table import bulk
from rpa import freq, gl, lind2
from smooth import shf

KF, DENSITY, QMAX = sqrt(2), 1 / pi, 14.


def kinetic_potential(r, z):
    """kinetic and potential energy per electron times r^2 (Hartree), from the bulk energy and the virial theorem"""
    def e(x):
        return sum(bulk(2, x, z))
    slope = (e(1.001 * r) - e(.999 * r)) / (.002 * r)
    return r * r * (-e(r) - r * slope), r * r * (2 * e(r) + r * slope)


def ring(q, z, rslist, strength, nodes=20, nf=48):
    """correlation energy per wave vector and per volume at each |q| and density (Hartree)"""
    u, w = freq(nf)
    x, wx = gl(nodes, 0, 1)
    kfs = [KF * sqrt(1 + s * z) for s in (1, -1) if 1 + s * z > 1e-12]
    v = 2 * pi / q
    out = np.zeros((len(q), len(rslist)))
    for j, rs in enumerate(rslist):
        for r, weight in zip(rs * x ** 2, wx * 2 * x * rs):
            t, pot = kinetic_potential(r, z)
            g = -strength * pi * (3 * (t - (1 + z * z) / 2) + 5 / 8 * pot) / (r * v)
            coupling = r * v * (1 - g / np.sqrt(1 + g ** 2))
            for i, k in enumerate(q):
                scale = max(k * k / 2 + k * KF, sqrt(max(DENSITY * k * k * coupling[i], 0)))       # single pairs or plasmon, whichever is faster
                p = sum(lind2(k, u * scale, kf) for kf in kfs)
                out[i, j] += weight * .5 * v[i] * ((p / (1 + coupling[i] * p) - p) * w).sum() * scale / pi
    return out / np.array(rslist) ** 2


@lru_cache(None)
def grid(z, rslist, strength, points=140):
    q = QMAX * KF * np.linspace(0, 1, points + 1)[1:] ** 2
    return q, ring(q, z, rslist, strength)


def shift(lattice, n, z, rslist, strength):
    """(smooth shift, bulk correlation energy) per electron at each density, Hartree"""
    a = cell(2, lattice, n)
    volume, b = abs(np.linalg.det(a)), 2 * pi * np.linalg.inv(a).T
    m = int(np.ceil(QMAX * KF / np.linalg.norm(b, axis=1).min() * 1.8)) + 1
    g = np.arange(-m, m + 1)
    q = np.sqrt(((np.array(np.meshgrid(g, g, indexing='ij')).reshape(2, -1).T @ b) ** 2).sum(1))
    q, count = np.unique(np.round(q[(q > 1e-9) & (q <= QMAX * KF)], 9), return_counts=True)
    qg, r = grid(z, rslist, strength)
    exchange = .5 * (count * 2 * pi / q * (shf(2, q, z, KF) - 1)).sum() / volume + .5 * madelung(a) + 4 * sqrt(2) / (3 * pi) * ((1 + z) ** 1.5 + (1 - z) ** 1.5) / 2
    t, wt = gl(400, 0, 1)
    k = QMAX * KF * t ** 2
    total, whole = [], []
    for j in range(len(rslist)):
        f = CubicSpline(np.sqrt(qg), r[:, j])
        cut = lambda y: np.exp(-(y / (.55 * QMAX * KF)) ** 6)                                         # same soft end for sum and integral
        whole.append((wt * 2 * t * QMAX * KF * k / (2 * pi) / DENSITY * cut(k) * f(np.maximum(np.sqrt(k), np.sqrt(qg[0])))).sum())
        total.append((count * cut(q) * f(np.sqrt(q))).sum() / volume / DENSITY)
    return exchange / np.array(rslist) + np.array(total) - np.array(whole), np.array(whole)


if __name__ == '__main__':
    RS = (5., 10., 20., 30.)
    for z, cells in ((0., (('square', 26), ('square', 58), ('triangular', 146))), (1., (('square', 21), ('square', 57), ('triangular', 139)))):
        print('balanced' if z == 0 else 'all spins alike', 'rs', RS, 'bulk correlation energy', [round(float(bulk(2, r, z)[2]), 4) for r in RS])
        base = {c: shift(*c, z, RS, 0.)[0] for c in cells}
        for strength in (1., 3.):
            res = {c: shift(*c, z, RS, strength) for c in cells}
            print('   field x %g (its bulk correlation energy: %s), shift / RPA shift:' % (strength, ' '.join('%.4f' % x for x in res[cells[0]][1])),
                  '; '.join('N%d %s' % (c[1], ' '.join('%.3f' % x for x in res[c][0] / base[c])) for c in cells), flush=True)
