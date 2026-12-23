#!/usr/bin/env python3
"""Start values for an L x L state from a trained l x l one (l < L): filters as they are, site biases by distance to the
edges, pair couplings from the pair with the same displacement and the nearest edges. python transfer.py small.npz L out.npz"""
import sys, numpy as np; sys.path.insert(0, '/home/claude/w/code'); import vmc
z = np.load(sys.argv[1]); L = int(sys.argv[2]); l = int(z['L']); K = int(z['K']); F, G = z['B'].shape
A, B = vmc.Model(l, K, F, G), vmc.Model(L, K, F, G); half = l // 2
def m1(x): return np.where(x < half, x, np.where(x >= L - half, x - (L - l), half))
x, y = np.divmod(np.arange(L * L), L); s2 = m1(x) * l + m1(y)
b = np.zeros((B.nsite, G), np.float32); b[B.site] = z['b'][A.site[s2]]
def mp(u, v):       # pair coordinates along one axis -> the small lattice, same displacement
    lo, hi = np.minimum(u, v), np.maximum(u, v); d = hi - lo; ok = d < l; room = L - 1 - hi; free = l - 1 - d
    t = np.where(lo <= room, np.minimum(lo, free // 2 + free % 2), free - np.minimum(room, free // 2)); t = np.clip(t, 0, np.maximum(free, 0))
    return np.where(u <= v, t, t + d), np.where(u <= v, t + d, t), ok
i, j = np.meshgrid(np.arange(L * L), np.arange(L * L), indexing='ij'); a1, a2, o1 = mp(x[i], x[j]); c1, c2, o2 = mp(y[i], y[j]); ok = o1 & o2
p, q = np.where(ok, a1 * l + c1, 0), np.where(ok, a2 * l + c2, 0); Jm = np.where(ok, z['J'][A.pair[p, q]], 0.)
cnt = np.bincount(B.pair.ravel(), minlength=B.npair); J = (np.bincount(B.pair.ravel(), Jm.ravel(), minlength=B.npair) / np.maximum(cnt, 1)).astype(np.float32)
np.savez(sys.argv[3], J=J, b=b, W=z['W'], B=z['B'], c=z['c'], a=z['a'])
r = np.hypot(x[i] - x[j], y[i] - y[j]); print('coupling by distance', [(k, round(float(Jm[(r > k - .5) & (r <= k + .5)].mean()), 5)) for k in (1, 2, 3, 5, 8, 10)])
