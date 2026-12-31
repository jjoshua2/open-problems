"""python uphill.py STATE.npz OUT.json [steps]: the tight clusters that starts.py could not take apart, pushed uphill only (a move counts when log|psi| rises). Where they end is a local maximum of |psi| near the cluster:
if it lies far below ordinary log|psi|, the cluster carries no weight. Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

from train import *

if __name__ == '__main__':
    import sys

    s, inst, p = load(sys.argv[1])
    E, T = Engine(inst, p, 'double'), int(sys.argv[3]) if len(sys.argv) > 3 else 3000
    n, rs, D, c = E.n, E.rs, E.dim, E.cell
    r = np.random.default_rng(9)
    ref = E.run(p, s['x'][:1024], 0)[0]
    m, f = np.array([[6, 9, 13, 20][i % 4] for i in range(32)]), np.array([[0.12, 0.25][(i // 4) % 2] for i in range(32)])
    N = len(m)
    X = s['x'][r.permutation(len(s['x']))[:N]].reshape(N, n, D) / rs
    near = lambda X: np.array([(c.nearest(x[:, None] - x[None], np)[1] < 0.8**2).sum(-1).max() - 1 for x in X])
    for i in range(N):
        o = X[i, r.integers(n)].copy()
        d, r2 = c.nearest(X[i] - o, np)
        j = np.argsort(r2)[: m[i]]
        X[i, j] = o + d[j] * f[i] + r.normal(size=(m[i], D)) * 0.02
    x = X.reshape(N, -1) * rs
    l, step, T0 = E.run(p, x, 0)[0], np.full(N, 0.02 * rs), time.time()
    for it in range(1, T + 1):
        one = r.random((N, n)) < np.where(r.random(N) < 0.5, 1.0, 3 / n)[:, None]  # all electrons, or about three
        y = x + step[:, None] * r.normal(size=x.shape) * np.repeat(one, D, 1)
        ln = E.run(p, y, 0)[0]
        up = ln > l
        x, l = np.where(up[:, None], y, x), np.where(up, ln, l)
        step = np.clip(step * np.exp(0.2 * (up - 0.2)), 1e-5 * rs, 0.3 * rs)
        if it % 500 == 0:
            k = near(x.reshape(N, n, D) / rs)
            tight = k >= 3
            print('%d: still a cluster %d; log psi of those minus the mean of ordinary places: highest %.0f; t %.0f' % (it, tight.sum(), (l[tight] - ref.mean()).max() if tight.any() else np.nan, time.time() - T0), flush=True)
    json.dump(dict(ordinary=ref.mean(), spread=ref.std(), size=m.tolist(), squeeze=f.tolist(), tight=k.tolist(), logpsi=(l - ref.mean()).tolist()), open(sys.argv[2], 'w'))
    print(sorted(zip(m[tight].tolist(), f[tight].tolist(), (l - ref.mean())[tight].round().tolist())))
