"""python starts_long.py STATE.npz [walkers] [moves]: starts_w.py for clusters of 20 and 32 electrons only, the slowest ones, with more moves; a chain that reaches ordinary log|psi| is dropped. Do the rest still climb, and does any gain weight?
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys
import time

from train import *

if __name__ == '__main__':
    s, inst, p = load(sys.argv[1])
    E, N, T = Engine(inst, p, 'double'), int(sys.argv[2]) if len(sys.argv) > 2 else 252, int(sys.argv[3]) if len(sys.argv) > 3 else 5120
    n, rs, D, c = E.n, E.rs, E.dim, E.cell
    r = np.random.default_rng(9)
    ref = E.run(p, s['x'][:1024], 0)[0]
    e0 = E.energy(p, s['x'][:1024])[0] / n * 1e6
    print('ordinary log psi %.1f +- %.1f, largest %.1f' % (ref.mean(), ref.std(), ref.max()))
    sizes = sorted({min(k, n) for k in (20, 64, 128, n)})
    m, f = np.array([sizes[i % len(sizes)] for i in range(N)]), np.array([[0.6, 0.4, 0.25, 0.12][(i // len(sizes)) % 4] for i in range(N)])
    X = np.resize(s['x'], (N, n * D)).reshape(N, n, D) / rs
    for i in range(N):
        o = X[i, r.integers(n)].copy()
        d, r2 = c.nearest(X[i] - o, np)
        j = np.argsort(r2)[: m[i]]
        X[i, j] = o + d[j] * f[i] + r.normal(size=(m[i], D)) * 0.02
    x = X.reshape(N, -1) * rs
    l = E.run(p, x, 0)[0]
    for q in (0.6, 0.4, 0.25, 0.12):
        print('squeezed to', q, [(k, round(float((l[(m == k) & (f == q)] - ref.mean()).max()))) for k in sizes])
    low, step, it, top, top_c = ref.min() - 3 * ref.std(), np.full(N, 0.02 * rs), 0, l.max(), -1e9
    nbf = lambda z: int(((c.nearest(z.reshape(n, 1, D) / rs - z.reshape(1, n, D) / rs, np)[1] < 1.0).sum(-1) - 1).max())
    while it < T and len(l):
        got = np.zeros(len(l))
        for _ in range(40):
            y = x + step[:, None] * r.normal(size=x.shape)
            ln = E.run(p, y, 0)[0]
            ok = np.log(r.uniform(size=len(l))) < 2 * (ln - l)
            x, l = np.where(ok[:, None], y, x), np.where(ok, ln, l)
            top, got = max(top, float(l.max())), got + ok / 40
        step = np.clip(step * np.exp(1.5 * (got - 0.4)), 1e-4 * rs, 0.3 * rs)
        it += 40
        left = l < low
        for j in np.flatnonzero(~left):
            top_c = max(top_c, float(l[j]))
        x, l, step, m, f = x[left], l[left], step[left], m[left], f[left]
        if it % 640 == 0 or not len(l):
            print(it, 'moves:', len(l), 'chains left', [(int(k), float(q), round(float(v - ref.mean())), nbf(z)) for k, q, v, z in zip(m, f, l, x)], flush=True)
    print('after', it, 'moves:', len(l), 'of', N, 'clusters still far below ordinary log psi; highest log psi seen %.1f above the largest ordinary one' % (top - ref.max()))
