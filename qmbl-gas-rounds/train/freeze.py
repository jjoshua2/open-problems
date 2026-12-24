"""python freeze.py STATE.npz [walkers] [moves]: random starts and plain moves of all electrons with the official rule for the step: when are the chains crystals?
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys
import time

from train import *

s, inst, p = load(sys.argv[1])
W, M = int(sys.argv[2]) if len(sys.argv) > 2 else 256, int(sys.argv[3]) if len(sys.argv) > 3 else 3000
E = Engine(inst, p)
c, n, rs, D = E.cell, E.n, E.rs, E.dim
r, T0 = np.random.default_rng(7), time.time()
y, l0, _ = E.sample(p, np.resize(s['x'], (W, n * D)), float(s['tau']), 60, 5)
e0 = E.energy(p, y)[0] / n * 1e6
ref = np.median(e0), np.median(l0), l0.std()
G = 2 * np.pi * np.linalg.inv(p['lattice']).T
z = np.where(np.arange(n)[:, None] < E.nup, 1.0, p['down'])
order = lambda x: abs((z * np.exp(1j * (x.reshape(len(x), n, D) / rs) @ G.T)).sum(1) / n).min(1)
q = np.percentile(order(y), 2)
print(sys.argv[1], 'a %.3f sqrt(rs): at rest E %.1f, order %.2f, 2%% below %.2f' % (p['a'] / rs**0.5, ref[0], order(y).mean(), q), flush=True)
x = (r.random((W, n, D)) * c.box).reshape(W, -1) * rs
st, done = 0.3 * (c.box.prod() / len(c.points)) ** (1 / D) / n ** (1 / D) * rs, 0
while done < M:
    x, l, a = E.sample(p, x, st**2, 50, 1000 + done, drift=0)
    done += 50
    if done <= 2000:
        st *= np.exp(a - 0.5)
    if done in (250, 500, 1000, 1500, 2000, 3000, 4000, 6000, 8000):
        e = np.clip(E.energy(p, x)[0] / n * 1e6, ref[0] - 400, ref[0] + 400)
        print('   %d: %.3f not ordered, %d far below, E %+.1f, step %.4f rs, t %.0f' % (done, (order(x) < q).mean(), (l < ref[1] - 8 * ref[2]).sum(), e.mean() - ref[0], st / rs, time.time() - T0), flush=True)
