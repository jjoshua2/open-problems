"""log psi in plain numpy from the geometry of vmcc.py, as the reference for logpsi-check: python refpsi.py STATE.npz OUT.npz"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, vmcc
z = np.load(sys.argv[1]); L, K = int(z['L']), int(z['K']); g = vmcc.Geo(L, K, 10 ** 6, per='per' in z and bool(z['per'])); p = {k: v.astype(np.float64) for k, v in vmcc.params(z, g).items()}
x = np.random.default_rng(5).choice(np.array([-1, 1], np.int8), (32, g.N)); x[16:] = np.where(np.random.default_rng(6).random((16, g.N)) < .85, 1, -1); lc = lambda t: np.log(np.cosh(t)); J = p['J'][g.pair]; out = []
for s in x.astype(float):
    v = .5 * (s @ J @ s - np.trace(J)); od = p['m'][g.site] @ s
    for R in range(g.N): t = sum(s[i] * p['W'][k] for k, i in enumerate(g.nbr[R]) if i < g.N); u = lc(t); v += p['a'] @ u + p['c'] @ np.tanh(u @ p['B'] + p['b'][g.site[R]]); od += p['d'] @ np.tanh(t)
    out.append(v + np.log(2 * np.cosh(od)))
np.savez(sys.argv[2], x=x, logpsi=np.array(out))
