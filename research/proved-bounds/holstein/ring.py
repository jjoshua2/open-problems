"""Two-sided proved bounds for one electron on a small Holstein ring (4 or 6 sites): all configurations with
at most M phonons are kept, whatever their positions.  See README.md.  usage: python3 ring.py N w g M"""
import sys
from itertools import combinations
import numpy as np
from scipy.sparse import csr_matrix

N, w, g, M = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
bars = np.array(list(combinations(range(M + N), N)))          # stars and bars, slack last
conf = np.diff(np.hstack([np.full((len(bars), 1), -1), bars]), axis=1) - 1
dim, base = len(conf), (M + 1) ** np.arange(N)
code = conf @ base
order = np.argsort(code)
find = lambda c: order[np.searchsorted(code[order], c @ base)]
tot, n0 = conf.sum(1), conf[:, 0]
rows, cols, vals = [], [], []
for shift in (1, -1):
    rows.append(np.arange(dim)); cols.append(find(np.roll(conf, shift, 1))); vals.append(np.ones(dim))
up = np.flatnonzero(tot < M)
more = conf[up].copy(); more[:, 0] += 1
j = find(more); v = g * np.sqrt(n0[up] + 1.0)
rows += [up, j]; cols += [j, up]; vals += [v, v]
W = csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim))
D = w * tot


def ground(D, E, n=6000):                                     # positive fixed-point iteration
    F = np.exp(-0.5 * np.cumsum(np.log(np.maximum(np.arange(M + 1), 1)))[n0] + tot * np.log(g / w) - 1.2 * (tot - n0))
    for it in range(n):
        G = W @ F / (D - E)
        q = (G @ F) / (F @ F)
        E += 1 - q
        F = np.maximum(0.25 * F + 0.75 * G / q, 1e-290)
        if it > 20 and it % 50 == 0 and np.ptp((W @ F) / F - D) < 3e-12: break
    return F, E


F, E = ground(D, -2 - 0.5 * g * g / w)
L = np.longdouble
upper = float((F.astype(L) * (D * F - W @ F)).sum() / (F.astype(L) ** 2).sum()) + 1e-10
c = 2 * g / w                                                 # more than M phonons: energy >= floor
floor = (w - g / c) * (M + 1) - g * c - 2
assert floor > upper + 1
D2 = D - np.where(tot == M, g * g * (n0 + 1) / (floor - upper) * (1 + 1e-13), 0)
F, _ = ground(D2, E)
hop = (W @ F) / F
lower = min(upper, float((D2 - hop - 1e-12 * (1 + D + hop)).min()))
print(f"N {N} w {w} g {g!r} M {M} dim {dim} floor {floor:.3f}\nlower {lower:.10f} upper {upper:.10f} gap {upper - lower:.1e}")
