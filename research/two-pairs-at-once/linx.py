"""python lin.py STATE.npz OUT CHUNKS N : energies in the space of B, pm B, X B, X2 B (B = e^U D D, X the lifts, X2 = X^ X^ D D / D D), with true local energies of every function; weights 1 / (1 + b |grad log psi|^2) of the samples taken back"""
import os, sys, json, time
LANES = int(os.environ.get('LANES', 3))
os.environ['XLA_FLAGS'] = f'--xla_force_host_platform_device_count={LANES} --xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
os.environ['JAX_PLATFORMS'] = 'cpu'
HERE = '/home/user/open-problems/qmbl-heg2d-pair-motion'
sys.path[:0] = [HERE + '/train', HERE]
from vmc import *
from engine import Engine
import jax, jax.numpy as jnp
from concurrent.futures import ThreadPoolExecutor
src = open('linked.py').read().split("mod = {'__name__'")[0].split('"""', 2)[2]
src = src.replace("return linked(p, x.reshape(n, 2) / rs, X)", "return jnp.concatenate([jnp.array([logabs]), linked(p, x.reshape(n, 2) / rs, X)])")
a = src.index("        Y0 = jax.lax.stop_gradient(Y)"); b = src.index("        return jnp.stack([pair_motion(p, x, Y), pm, X, pm2, cross, X2])")
src = src[:a] + "        return jnp.stack([1.0, pair_motion(p, x, Y), X, X2])\n" + src[b:].split('\n', 1)[1]
ns = {'__name__': 'probe0'}; exec(compile(src, 'lin', 'exec'), ns)
t = ns['src']
for a, b in (("return jax.lax.map(lambda y: single(params, y), x, batch_size=8)", "return lambda y: single(params, y)"), ("def apply_fn(params, x):", "def apply_fn(params):")):
    assert t.count(a) == 1, a
    t = t.replace(a, b)
m2 = {'__name__': 'probe'}; exec(compile(t, 'probe', 'exec'), m2)
f_, out, chunks, N = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
s = dict(np.load(f_, allow_pickle=True)); kw = json.loads(str(s['cfg'])); c = make_cfg(**kw)
p = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}
p = unflat(s['avg'], p, [str(k) for k in s['keys']])
E = Engine(c, p); n, rs = c.n, c.rs; cap2 = 25 * (5 / rs) ** 1.55
rng = np.random.default_rng(int(os.environ.get('SEED', 5)))
build = m2['build'](dict(params=dict(N_up=n // 2, N_dn=n // 2, rs=rs), count=p['cl'].size))
eye = jnp.eye(2 * n).reshape(-1, 4, 2 * n)

def one(q, x):
    F = build(q)
    v0 = F(x)
    def d(v):
        g = lambda z: jax.jvp(F, (z,), (v,))[1]
        return jax.jvp(g, (x,), (v,))
    d1, d2 = jax.lax.map(jax.vmap(d), eye)
    d1, d2 = d1.reshape(2 * n, -1), d2.reshape(2 * n, -1)
    gl, ll = d1[:, 0], d2[:, 0].sum()
    lap = d2[:, 1:].sum(0) + 2 * gl @ d1[:, 1:] + v0[1:] * (ll + gl @ gl)  # of g_i B, over B
    return v0, lap
g = jax.jit(jax.vmap(one, (None, 0)))
def terms(x, m=8):
    parts = np.array_split(np.arange(len(x)), len(x) // m)
    def lane(k):
        q = jax.device_put({a: jnp.asarray(b) for a, b in p.items()}, jax.devices()[k]); r = {}
        for i in range(k, len(parts), LANES): r[i] = [np.asarray(a) for a in g(q, jax.device_put(jnp.asarray(x[parts[i]]), jax.devices()[k]))]
        return r
    r = {}
    with ThreadPoolExecutor(LANES) as pool:
        for a in pool.map(lane, range(LANES)): r.update(a)
    return [np.concatenate([r[i][j] for i in range(len(parts))]) for j in (0, 1)]
x, mc = np.resize(s['x'], (4096, s['x'].shape[1])), float(s['mc'])
x, _ = E.sample(p, x, mc, 30, cap2, rng.integers(2**62), 0.0)
b = 1 / np.median((E.run(p, x, 1)[2] ** 2).sum(1)); x, _ = E.sample(p, x, mc, 20, cap2, rng.integers(2**62), b)
A, t0 = [], time.time()
for k in range(chunks):
    x, ac = E.sample(p, x, mc, 12, cap2, rng.integers(2**62), b)
    y = x[rng.permutation(len(x))[:N]]
    e = E.energy(p, y)[0]; w = 1 / (1 + b * (E.run(p, y, 1)[2] ** 2).sum(1))
    v, lap = terms(y); q = v[:, 1:4].sum(1); tq = lap[:, :3].sum(1)
    f = v[:, 1:] / q[:, None]; h = -0.5 * lap / q[:, None] + (e + 0.5 * tq / q)[:, None] * f
    A.append([w, e, f, h, y]); W, e, f, h, Y_ = [np.concatenate([a[i] for a in A]) for i in range(5)]
    np.savez(out, n=n, w=W, e=e, f=f, h=h, x=Y_)
    u = 1e6 / n; S = (f * W[:, None]).T @ f / W.sum(); H = (f * W[:, None]).T @ h / W.sum(); one_ = np.ones(4); one_[3] = 0; e0 = W @ e / W.sum()
    print(k, f't {time.time() - t0:.0f} E {e0 * u:.1f}', 'check', (one_ @ H @ one_) * u, 'force on X2', -u * ((one_ @ H)[3] + H[3] @ one_ - 2 * e0 * (S @ one_)[3]) / 2, 'cost', u * (H[3, 3] - 2 * e0 * 0 - e0 * S[3, 3]), flush=True)
