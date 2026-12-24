"""python cost.py STATE.npz STRENGTH LIMIT ...: what the pull costs in energy, 1/2 <|grad B|^2> / n with the samples of the state without it, weighted by exp(2 B)"""
import sys

from pull import *

s, inst, p = load(sys.argv[1])
E0 = Engine(inst, {k: v for k, v in p.items() if k not in ('order', 'pull')})
x = s['x']
for i in range(3):
    x, _, _ = E0.sample(p, x, float(s['tau']), 10, 50 + i)
la, _, g, _ = E0.run(p, x, 1)
for b, q in zip(sys.argv[2::2], sys.argv[3::2]):
    o, l = star(p, p['lattice'].shape[0]), np.array([float(b), float(q)])
    E1 = Engine(inst, {**p, 'order': o, 'pull': l})
    lb, _, gb, _ = E1.run(p, x, 1)
    w = np.exp(2 * (lb - la))
    c = ((gb - g) ** 2).sum(1) / 2 / E0.n * 1e6
    m = (w * c).sum() / w.sum()
    print(f'strength {b} limit {q}: cost {m:.3f} +- {np.sqrt((w**2 * (c - m) ** 2).sum()) / w.sum():.3f} uHa per electron, touches {(lb != la).mean():.3f} of the samples, mean weight {w.mean():.4f}', flush=True)
