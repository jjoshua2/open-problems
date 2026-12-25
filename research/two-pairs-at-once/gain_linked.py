"""python gain_linked.py TRAIN.npz OUT CHUNKS N : gain of letting two pairs move at once, forces and curvatures on samples of psi^2 (1 + b |grad log psi|^2) weighted back; only 1/q and lifts/q may follow (a lower limit)"""
import os, sys, json, time
LANES = int(os.environ.get('LANES', 3))
os.environ['XLA_FLAGS'] = f'--xla_force_host_platform_device_count={LANES} --xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1'
os.environ['JAX_PLATFORMS'] = 'cpu'
import numpy as np
sys.path.insert(0, '.')
import linked
import jax, jax.numpy as jnp
from concurrent.futures import ThreadPoolExecutor
from vmc import *
from engine import Engine
f_, out, chunks, N = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
s = dict(np.load(f_, allow_pickle=True)); kw = json.loads(str(s['cfg'])); c = make_cfg(**kw)
p = {k[2:]: np.asarray(v, float) for k, v in s.items() if k.startswith('p_')}
keys = [str(k) for k in s['keys']]
p = unflat(s['avg'], p, keys)
E = Engine(c, p)
n, rs, box = c.n, c.rs, c.L * c.rs
cap2 = 25 * (5 / c.rs) ** 1.55
rng = np.random.default_rng(int(os.environ.get('SEED', 5)))
f = linked.build(n, rs, p['cl'].size)
def terms(x):
    x = np.asarray(x, float); parts = np.array_split(np.arange(len(x)), -(-len(x) // 32))
    def lane(k):
        q = jax.device_put({a: jnp.asarray(b) for a, b in p.items()}, jax.devices()[k]); r = {}
        for i in range(k, len(parts), LANES):
            y = x[parts[i]]; m = len(y); y = np.resize(y, (32, x.shape[1]))
            r[i] = np.asarray(f(q, jax.device_put(jnp.asarray(y), jax.devices()[k])))[:m]
        return r
    with ThreadPoolExecutor(LANES) as pool:
        r = {}
        for a in pool.map(lane, range(LANES)): r.update(a)
    o = np.concatenate([r[i] for i in range(len(parts))])
    pm, _, X, pm2, cr, X2 = o.T
    q = 1 + pm + X
    return np.stack([1 / q, X / q, pm2 / q, 2 * cr / q, X2 / q], 1)
x, mc = np.resize(s['x'], (4096, s['x'].shape[1])), float(s['mc'])
x, _ = E.sample(p, x, mc, 30, cap2, rng.integers(2**62), 0.0)
g = E.run(p, x, 1)[2]; guide = 1 / np.median((g**2).sum(1))
x, _ = E.sample(p, x, mc, 20, cap2, rng.integers(2**62), guide)
R = []
t0 = time.time()
for k in range(chunks):
    x, ac = E.sample(p, x, mc, 12, cap2, rng.integers(2**62), guide)
    i = rng.permutation(len(x))[:N]; y = x[i]
    e = E.energy(p, y)[0]; w = 1 / (1 + guide * (E.run(p, y, 1)[2] ** 2).sum(1))
    T = terms(y); med = np.median(e); b = np.median(abs(e - med)); ec = np.clip(e, med - 50 * b, med + 50 * b)
    m = N // 2; mv = []
    for step in (0.01, 1.0):
        z, _ = E.sample(p, y[:m], step * mc, 1, cap2, rng.integers(2**62), guide)
        d = z - y[:m]; d -= box * np.round(d / box)
        v = np.sqrt(w[:m] / (1 + guide * (E.run(p, z, 1)[2] ** 2).sum(1)))
        mv.append((terms(z) - T[:m], v, (d * d).mean(1)))
    R.append(dict(e=ec, w=w, T=T, **{f'{a}{j}': u for j, q in enumerate(mv) for a, u in zip(('d', 'v', 's'), q)}))
    A = {q: np.concatenate([r[q] for r in R]) for q in R[0]}
    np.savez(out, n=n, **A)
    w, T, e = A['w'], A['T'], A['e']; T = T - w @ T / w.sum(); de = e - w @ e / w.sum()
    F = -(w * de) @ T / w.sum(); Fe = np.sqrt(((w * de)[:, None] ** 2 * (T + 0) ** 2).sum(0)) / w.sum()
    D = sum(part * (A[f'd{j}'] * A[f'v{j}'][:, None]).T @ A[f'd{j}'] / (2 * A[f'v{j}'] @ A[f's{j}']) for j, part in ((0, 0.15), (1, 1.0)))
    u = 1e6 / n; res = []
    for name, ks in (('1/q, lifts', [0, 1]), ('+ all second order', [0, 1, 2, 3, 4]), ('+ sum with one factor', None)):
        if ks is None:
            B = np.zeros((5, 3)); B[0, 0] = B[1, 1] = 1; B[2:, 2] = 1
        else: B = np.eye(5)[:, ks]
        Dk, Fk = B.T @ D @ B, B.T @ F; d = np.linalg.solve(Dk + 1e-6 * np.diag(np.diag(Dk)), Fk)
        res.append(f'{name}: {Fk @ d * u:.1f} (coef {np.array2string(d, precision=3, suppress_small=True)})')
    print(k, f'E {(w @ e / w.sum()) * u:.1f} t {time.time() - t0:.0f} | F uHa/e', np.round(F * u, 1), '+-', np.round(Fe * u, 1), '| ' + ' | '.join(res), flush=True)
