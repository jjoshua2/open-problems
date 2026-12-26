"""Targets for the 2D gas (square cells, Gamma, closed shells) at the level of good fixed-node energies: E_N = e_inf + smooth shift + lambda x free-electron shell term.

Balanced gas. rs 10, 20, 30: e_inf and lambda fitted to three or more fixed-node energies per density (fixed_node_2d.csv). rs 1: the same with published
fixed-node energies of 26 and 42 electrons and published averaged energies of 50, 74 and 114 (averaged_2d.csv, 2009). rs 5: a published fixed-node energy of
58 electrons, lambda in between. A cell with a fixed-node energy of its own gets that energy.
All these energies use the zeros of ordinary backflow. At rs 5 and denser, newer states with better zeros lie lower (beyond_2d.csv). With beyond=True, the
default, the targets start from those: at rs 1 from 18, 42 and 58 electrons and the averages, less LEFT of the correlation energy, which is about what a
trained state still misses; the published energy of 26 electrons is left out there, because it lies 1.5 mHa above the formula through all the others.
At rs 5 from a projection of our own that keeps the zeros of such a state for 58 electrons (iterated/dmc.py). That state misses 0.14% of the correlation energy
against its own projection. At rs 10 two such states are known (58 electrons with three-stage backflow, 26 with correlated pairs on top). Less the same 0.14%
they lie about 50 uHa/e below the level of ordinary zeros, so BETTER lowers the balanced targets there by that much.
beyond=False gives the level of ordinary zeros, which refit_rule.py needs.
All spins alike, rs 5 to 40: e_inf from 31 published averaged energies (2024). lambda = 1 / (published fixed-node mass) at rs 5 and 10 (arXiv:1208.6317),
which lies inside the bracket that upper bounds give: a cell with a negative shell term bounds lambda from below, one with a positive term from above.
The balanced energies of the 2024 study are not used: they need a shift 40% larger than theory, and our fixed-node energies lie about 125 (rs 10) and
67 uHa/e (rs 20) higher.

Fixed-node energies are upper bounds, so the exact energy lies lower still."""
import csv

import numpy as np

from averaged_2d import fit, rows as averaged_rows, shifts, smooth_shift
from heg import hf
from heg_table import bulk

FLOOR = {1.: 1e-3}                                               # allowance as a share of the energy: zeros of different quality at different sizes
LEFT = .004                                                      # share of the correlation energy that a trained state misses
BETTER = {10.: (50., 20.)}                                       # uHa per electron that better zeros add, and its error
LAMBDA_ALIKE = {5.: 1.35, 10.: 1.43, 20.: 1.6, 30.: 1.75, 40.: 1.85}
BALANCED, ALIKE = (26, 42, 58, 74, 90, 114), (21, 37, 57, 69, 113)


def shell(n, rs, alike):
    t, _, closed = hf(2, 'square', n, n if alike else n // 2, 0 if alike else n // 2)
    assert closed, n
    return 1e6 * (t - (1. if alike else .5)) / rs ** 2


def fixed_node(beyond=False):
    d = {}
    for name in ('fixed_node_2d.csv', 'beyond_2d.csv')[:1 + beyond]:
        for r in csv.DictReader(open(name)):
            d.setdefault(float(r['rs']), {})[int(r['N'])] = (1e6 * float(r['energy']), 1e6 * float(r['sigma']))
    if beyond:
        del d[1.][26]
    return d


def solve(points, rs):
    """least squares for (e_inf, lambda) from fixed-node energies and, at rs 1, averaged ones; returns values, covariance and misses"""
    n = [k for k in points if k >= 26 or 26 not in points]
    y = [points[k][0] - smooth_shift(0., 'square', rs, k) for k in n]
    s = [np.hypot(points[k][1], FLOOR.get(rs, 2e-4) * abs(points[k][0])) for k in n]
    a = [(1., shell(k, rs, False)) for k in n]
    if rs == 1.:
        for k, v in averaged_rows().items():
            for m, e, err in v if k[0] == 'dn09' and k[3] == rs else ():
                y.append(e - sum(shifts(0., k[2], rs, m)))
                s.append(np.hypot(err, FLOOR[rs] * abs(e)))
                a.append((1., 0.))
                n.append('averaged %d' % m)
    y, s, a = np.array(y), np.array(s), np.array(a)
    x = np.linalg.lstsq(a / s[:, None], y / s, rcond=None)[0]
    miss = y - a @ x
    spread = max(1., ((miss / s) ** 2).sum() / (len(y) - 2))
    return x, np.linalg.inv((a / s[:, None]).T @ (a / s[:, None])) * spread, dict(zip(n, miss))


def models(beyond=True):
    """(alike, rs) -> (e_inf, lambda, covariance, misses)"""
    out, points = {}, fixed_node(beyond)
    for rs, p in points.items():
        if len(p) > 1:
            x, c, miss = solve(p, rs)
            out[False, rs] = (*x, c, miss)
    lam = float(np.interp(np.log(5.), np.log([1., 10.]), [out[False, 1.][1], out[False, 10.][1]]))
    (n, (e, _)), = points[5.].items()
    k, err = shell(n, 5., False), .15
    out[False, 5.] = (e - smooth_shift(0., 'square', 5., n) - lam * k, lam, np.array([[(err * k) ** 2 + (2e-4 * e) ** 2, -err ** 2 * k], [-err ** 2 * k, err ** 2]]), {})
    for rs, e in fit('azadi24', 1., ())[0].items():
        if rs in LAMBDA_ALIKE:
            out[True, rs] = (e, LAMBDA_ALIKE[rs], np.diag([(1e-4 * e) ** 2, .1 ** 2]), {})
    return out


def targets(beyond=True):
    """problem id -> (energy per electron in Hartree, error, note)"""
    out, known = {}, fixed_node(beyond)
    for (alike, rs), (e, lam, c, _) in models(beyond).items():
        for n in ALIKE if alike else BALANCED:
            if rs == 1. and n < 58 and not (beyond and n == 26):
                continue                                         # dense_2d.py
            k = shell(n, rs, alike)
            t, s = e + smooth_shift(float(alike), 'square', rs, n) + lam * k, float(np.array([1, k]) @ c @ np.array([1, k])) ** .5
            note = 'size formula through fixed-node energies'
            if beyond and rs == 1.:
                left = LEFT * 1e6 * abs(float(bulk(2, rs, 0.)[2]))
                t, s, note = t - left, np.hypot(s, .75 * left), 'size formula through states with better zeros, less what a trained state misses'
            elif beyond and rs == 5. and not alike:
                note = 'size formula through a projection with better zeros'
            if not alike and n in known.get(rs, {}) and rs > 1.:
                t, s = known[rs][n][0], max(known[rs][n][1], 1.)
                note = 'fixed-node energy of this cell'
            if beyond and rs in BETTER and not alike:
                t, s, note = t - BETTER[rs][0], np.hypot(s, BETTER[rs][1]), note + ', less what better zeros add'
            out['HEG2D/square_%d_P_%d_%d_%g' % (n, n if alike else n // 2, 0 if alike else n // 2, rs)] = (t * 1e-6, s * 1e-6, note)
    return out


def brackets(best):
    """What upper bounds say about lambda with all spins alike: rs -> (highest lower bound, lowest upper bound), each with its cell"""
    out = {}
    for (alike, rs), (e, *_) in models().items():
        if alike:
            v = [((1e6 * best[i] - e - smooth_shift(1., 'square', rs, n)) / shell(n, rs, True), n) for n in ALIKE
                 for i in ['HEG2D/square_%d_P_%d_0_%g' % (n, n, rs)] if i in best]
            out[rs] = max(x for x in v if shell(x[1], rs, True) < 0), min(x for x in v if shell(x[1], rs, True) > 0)
    return out


if __name__ == '__main__':
    for beyond, ((alike, rs), (e, lam, c, miss)) in [(b, m) for b in (False, True) for m in sorted(models(b).items()) if not b or not m[0][0] and m[0][1] <= 5]:
        print('better zeros,' if beyond else '','all alike' if alike else 'balanced ', 'rs %-3g e_inf %.0f(%.0f) uHa/e, lambda %.2f(%.2f)' % (rs, e, c[0, 0] ** .5, lam, c[1, 1] ** .5),
              ' misses ' + ', '.join('%s: %.0f' % q for q in miss.items()) if miss else '')
    best = {r['instance_id']: min(float(x) for x in (r['listed_energy'], r['our_energy']) if x) for r in csv.DictReader(open('data/progress.csv')) if r['listed_energy'] or r['our_energy']}
    for rs, (low, high) in sorted(brackets(best).items()):
        print('all alike, rs %-3g upper bounds put lambda between %.2f (%d electrons) and %.2f (%d)' % (rs, *low, *high))
    for i, (t, s, note) in targets().items():
        if i in best:
            print('%-28s target %.6f(%.6f) best state %.6f, %5.0f uHa/e above, %s' % (i, t, s, best[i], 1e6 * (best[i] - t), note))
