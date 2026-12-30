"""python starts.py STATE.npz [walkers] [moves]: tight clusters of 4 to all electrons as starting points, plain moves: do all of them come apart, and is log|psi| of any cluster above that of ordinary positions?
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import sys
import time

from train import *

if __name__ == '__main__':
    s, inst, p = load(sys.argv[1])
    E, N, T = Engine(inst, p, 'double'), int(sys.argv[2]) if len(sys.argv) > 2 else 252, int(sys.argv[3]) if len(sys.argv) > 3 else 5120
    n, rs, D, c = E.n, E.rs, E.dim, E.cell
    r = np.random.default_rng(8)
    ref = E.run(p, s['x'][:1024], 0)[0]
    e0 = E.energy(p, s['x'][:1024])[0] / n * 1e6
    print('ordinary log psi %.1f +- %.1f, largest %.1f' % (ref.mean(), ref.std(), ref.max()))
    sizes = sorted({min(k, n) for k in (4, 6, 9, 13, 20, 32, 64, 128, n)})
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
    step, it = np.full(N, 0.02 * rs), 0
    top = l.copy()
    while it < T and (l < ref.min() - 3 * ref.std()).any():  # each walker with its own step
        got = np.zeros(N)
        for _ in range(40):
            y = x + step[:, None] * r.normal(size=x.shape)
            ln = E.run(p, y, 0)[0]
            ok = np.log(r.uniform(size=N)) < 2 * (ln - l)
            x, l = np.where(ok[:, None], y, x), np.where(ok, ln, l)
            top, got = np.maximum(top, l), got + ok / 40
        step = np.clip(step * np.exp(1.5 * (got - 0.4)), 1e-4 * rs, 0.3 * rs)
        it += 40
        if it in (40, 160, 640, 1280, 2560, 5120):
            print(it, 'moves: lowest log psi %.0f, median %.0f, highest %.0f' % (l.min(), np.median(l), l.max()), flush=True)
    print('low ones, log psi', np.sort(l[l < ref.min() - 3 * ref.std()]).round(1).tolist(), flush=True)
    e = E.energy(p, x)[0] / n * 1e6
    d = c.nearest(x.reshape(N, n, 1, D) / rs - x.reshape(N, 1, n, D) / rs, np)[1]
    nb = ((d < 1.0).sum(-1) - 1).max(1)
    low = l < ref.min() - 3 * ref.std()
    print('after', it, 'moves: far below ordinary log psi', int(low.sum()), sorted(zip(m[low].tolist(), f[low].tolist())), '; most neighbours within one rs', nb.max(), '; highest log psi seen %.1f above the largest ordinary one' % (top.max() - ref.max()), '; energies: median %.1f, ordinary %.1f, lowest %.1f, ordinary %.1f' % (np.median(e), np.median(e0), e.min(), e0.min()))
