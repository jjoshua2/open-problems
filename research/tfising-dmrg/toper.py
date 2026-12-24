#!/usr/bin/env python3
"""Start values for a periodic L x L state: python toper.py SRC.npz L OUT.npz [K]. SRC is an open state (its centre is used) or a smaller periodic one."""
import sys, numpy as np, vmcc
z = np.load(sys.argv[1]); L = int(sys.argv[2]); K = int(z['K']); l = int(z['L']); g = vmcc.Geo(L, min(K, L if L % 2 else L - 1), per=True); per = 'per' in z and bool(z['per'])
p = {k: v for k, v in vmcc.params(z, g).items()}; J = np.zeros(g.npair, np.float32)
if per:
    s = vmcc.Geo(l, K, per=True); look = {tuple(d): z['J'][i] for i, d in enumerate(s.disp)}; b, m = z['b'][:1], z['m'][:1]
else:
    s = vmcc.Geo(l, K, 10 ** 6); c = l // 2; q = c * l + c; look = {}; b, m = z['b'][s.site[q]][None], p['m'][s.site[q]][None] if 'm' in z else np.zeros(1, np.float32)
    for dx in range(l):
        for dy in range(dx, l):
            x0, y0 = (l - dx) // 2, (l - dy) // 2; look[dx, dy] = z['J'][s.pair[x0 * l + y0, (x0 + dx - (x0 + dx >= l)) * l + (y0 + dy - (y0 + dy >= l))]]
for i, d in enumerate(g.disp): J[i] = look.get(tuple(d), 0.)
J[0] = 0; W = z['W']
if g.K < K: r = np.arange(K) - K // 2; ok = np.abs(r) <= g.K // 2; W = W[np.outer(ok, ok).ravel()]
np.savez(sys.argv[3], J=J, W=W, B=z['B'], b=b, c=z['c'], a=z['a'], m=np.asarray(m, np.float32), d=p['d'])
print('K', g.K, 'J by displacement', [(tuple(map(int, d)), round(float(v), 4)) for d, v in zip(g.disp, J)][:10])
