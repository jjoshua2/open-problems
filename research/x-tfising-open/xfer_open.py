#!/usr/bin/env python3
"""Start an open L x L state from a trained open l x l state (l < L), keeping the odd (magnetisation) part m, d.
Site terms by distance to the edges; pair couplings from the pair with the same displacement and nearest edges.
python xfer_open.py SRC.npz L OUT.npz"""
import sys, numpy as np, vmcc
z = np.load(sys.argv[1]); L = int(sys.argv[2]); l = int(z['L']); K = int(z['K'])
A = vmcc.Geo(l, K, 10 ** 6); B = vmcc.Geo(L, K, 10 ** 6); pa = vmcc.params(z, A); half = l // 2
def m1(x): return np.where(x < half, x, np.where(x >= L - half, x - (L - l), half))
x, y = np.divmod(np.arange(L * L), L); s2 = m1(x) * l + m1(y)
b = np.zeros((B.nsite, z['B'].shape[1]), np.float32); b[B.site] = pa['b'][A.site[s2]]
m = np.zeros(B.nsite, np.float32); m[B.site] = pa['m'][A.site[s2]]
def mp(u, v):
    lo, hi = np.minimum(u, v), np.maximum(u, v); d = hi - lo; ok = d < l; room = L - 1 - hi; free = l - 1 - d
    t = np.where(lo <= room, np.minimum(lo, free // 2 + free % 2), free - np.minimum(room, free // 2)); t = np.clip(t, 0, np.maximum(free, 0))
    return np.where(u <= v, t, t + d), np.where(u <= v, t + d, t), ok
i, j = np.meshgrid(np.arange(L * L), np.arange(L * L), indexing='ij'); a1, a2, o1 = mp(x[i], x[j]); c1, c2, o2 = mp(y[i], y[j]); ok = o1 & o2
p, q = np.where(ok, a1 * l + c1, 0), np.where(ok, a2 * l + c2, 0); Jm = np.where(ok, z['J'][A.pair[p, q]], 0.)
cnt = np.bincount(B.pair.ravel(), minlength=B.nfull); J = (np.bincount(B.pair.ravel(), Jm.ravel(), minlength=B.nfull) / np.maximum(cnt, 1)).astype(np.float32)
np.savez(sys.argv[3], J=J, b=b, W=z['W'], B=z['B'], c=z['c'], a=z['a'], m=m, d=pa['d'], L=L, K=K, h=float(z['h']))
print('wrote', sys.argv[3], 'J', J.shape, 'b', b.shape)
