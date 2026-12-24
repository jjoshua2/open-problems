"""tight clusters of 4 to 58 electrons as starting points: do they fall apart, and does any gain log psi against ordinary chains?"""

from vmc import *

s = dict(np.load(sys.argv[1], allow_pickle=True))
c = make_cfg(**json.loads(str(s['cfg'])))
p = {k[2:]: np.asarray(v) for k, v in s.items() if k.startswith('p_')}
R = Runner(c, sorted(p))
L = c.L * c.rs
r = np.random.default_rng(8)
sizes = sorted({min(k, c.n) for k in (4, 6, 9, 13, 17, 23, 32, 45, c.n)})
sizes = (sizes * 9)[:9]
N = 252
X = s['x'][:N].copy().reshape(N, c.n, 2)
m = np.array([sizes[i % 9] for i in range(N)])
f = np.array([[0.6, 0.4, 0.25, 0.12][(i // 9) % 4] for i in range(N)])
for i in range(N):
    o = X[i, r.integers(c.n)].copy()
    d = X[i] - o
    d -= L * np.round(d / L)
    j = np.argsort((d**2).sum(1))[: m[i]]
    X[i, j] = o + d[j] * f[i] + r.normal(size=(m[i], 2)) * 0.02 * c.rs
x = (X % L).reshape(N, -1)
lp = lambda x: np.asarray(R.lp(p, R.sh(x))).ravel()
l = lp(x)
lp0 = l.copy()
ref = lp(s['x'][:1024])
print('ordinary log psi %.1f +- %.1f, max %.1f' % (ref.mean(), ref.std(), ref.max()))
top = l.copy()
for F in (0.6, 0.4, 0.25, 0.12):
    print('squeeze', F, [(k, round(float(l[(m == k) & (f == F)].max()))) for k in sizes])
# random walk with a step per chain, tuned by its own acceptance
off = lambda st: jax.pmap(lambda p, x, k, sg, n: jax.lax.map(lambda t: walk(p, *t), (x, k, sg)), in_axes=(None, 0, 0, 0, None), static_broadcasted_argnums=4)


def walk(p, x, k, sg):
    def st(q, k):
        x, l = q
        a, b = jax.random.split(k)
        y = x + sg * jax.random.normal(a, x.shape, x.dtype)
        ln = R.m.logpsi(p, y)[1]
        ac = jnp.log(jax.random.uniform(b)) < 2 * (ln - l)
        return (jnp.where(ac, y, x), jnp.where(ac, ln, l)), (ac, ln * ac + l * (1 - ac))

    (x, l), (a, h) = jax.lax.scan(st, (x, R.m.logpsi(p, x)[1]), jax.random.split(k, 60))
    return x, l, a.mean(), h.max()


W = jax.pmap(lambda p, x, k, sg: jax.lax.map(lambda t: walk(p, *t), (x, k, sg)), in_axes=(None, 0, 0, 0))
S0 = c.rs / 5
sg = np.full(N, 0.01 * S0)
key = jax.random.PRNGKey(3)
T = time.time()
it = 0
while time.time() - T < float(sys.argv[2]):
    key, k = jax.random.split(key)
    x, l, a, h = [np.asarray(q).reshape(N, *q.shape[2:]) for q in W(p, R.sh(x), R.sh(jax.random.split(k, N)), R.sh(sg))]
    sg = np.clip(sg * np.exp(1.5 * (a - 0.4)), 1e-5 * S0, 0.35 * S0 * (c.rs / 5) ** -0.2)
    top = np.maximum(top, h)
    it += 1
    if it % 12 == 0:
        y = x.reshape(N, c.n, 2)
        d = y[:, :, None] - y[:, None]
        d -= L * np.round(d / L)
        nb = ((np.sqrt((d**2).sum(-1)) < 1.5 * c.rs).sum(-1) - 1).max(1)
        print(
            it,
            'log psi min %.0f med %.0f max %.0f' % (l.min(), np.median(l), l.max()),
            'most neighbors within 1.5 rs: max',
            nb.max(),
            'chains above 8:',
            (nb > 8).sum(),
            'steps',
            np.percentile(sg, [0, 50]).round(4),
            't %.0f' % (time.time() - T),
            flush=True,
        )
print('highest log psi seen in any chain %.1f' % top.max())
e = R.energy(p, x)
print('final energies: median %.0f, further than .87 Ha: %d' % (np.median(e) / c.n * 1e6, (abs(e - np.median(e)) > bad_(c)).sum()))
st = l < ref.min() - 30
if st.any():
    print(
        'still packed: %d chains' % st.sum(),
        sorted({(int(a), float(b)) for a, b in zip(m[st], f[st])}),
        'their log psi at most %.0f, ordinary at least %.0f' % (l[st].max(), ref.min()),
        'highest gain over their own start %.0f' % (l[st] - lp0[st]).max(),
    )
