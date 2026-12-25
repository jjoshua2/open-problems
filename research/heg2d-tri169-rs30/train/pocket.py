from vmc import *

s = dict(np.load(sys.argv[1], allow_pickle=True))
c = make_cfg(**json.loads(str(s['cfg'])))
p = {k[2:]: np.asarray(v) for k, v in s.items() if k.startswith('p_')}
p = unflat(s['avg'], p, [str(k) for k in s['keys']])  # the averaged numbers, which export.py writes
R = Runner(c, sorted(p), Engine(c, p) if Engine else None)
r = np.random.default_rng(31)
x = spread(c, r.uniform(size=(2048, c.n, 2))).reshape(2048, -1)
key = jax.random.PRNGKey(1)
T = time.time()
for i, (mc, n) in enumerate([(f_ * float(s['mc']), n_) for f_, n_ in [(0.02, 40), (0.1, 40), (0.4, 40), (1, 60), (1, 60), (1, 60), (1, 60)]]):
    key, k = jax.random.split(key)
    x, a = R.sample(p, x, k, mc, n)
    e = R.energy(p, x) / c.n * 1e6
    l = R.lp(p, x)
    b = abs(e - np.median(e)) > bad_(c) / c.n * 1e6
    print(
        i,
        'acc %.2f med %.0f nbad %d' % (a, np.median(e), b.sum()),
        'logpsi med %.1f sd %.1f bad:' % (np.median(l), l.std()),
        l[b].round(1)[:12],
        e[b].round()[:8],
        't %.0f' % (time.time() - T),
        flush=True,
    )
good = np.where(~b)[0][:300]
bad = np.where(b)[0]


def feat(X):
    X = X.reshape(-1, 2)
    d = X[:, None] - X[None]
    d = nearest(d, box(c) * c.rs)
    rr = np.sqrt((d**2).sum(-1)) / c.rs + 9 * np.eye(c.n)
    sp = np.r_[np.zeros(c.nup), np.ones(c.n - c.nup)]
    sm = sp[:, None] == sp[None]
    nb = (rr < 1.5).sum(1)
    S = [abs(np.exp(2j * np.pi * X @ np.linalg.inv(box(c) * c.rs) @ np.array(g)).sum()) ** 2 / c.n for g in [(1, 0), (0, 1), (1, 1), (1, -1), (2, 0), (0, 2)]]
    return [rr.min(), np.where(sm, rr, 9).min(), nb.max(), nb.min(), *S]


print('good mean', np.mean([feat(x[i]) for i in good], 0).round(2), 'max', np.max([feat(x[i]) for i in good], 0).round(2))
for i in bad[:8]:
    print('bad', i, np.round(feat(x[i]), 2))
