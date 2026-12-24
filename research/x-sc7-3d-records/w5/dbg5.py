import os, sys, numpy as np
sys.argv = ['x', '10', '/tmp/none5.npz', '0', 'ci/ci_rs10.npz', '112']
os.environ["INIT"] = "ck/start10_112.npz"; os.environ["THREEINIT"] = "1e-3"; os.environ["THREE"] = "1"; os.environ["CHUNK"] = "32"; os.environ["DAMP"] = "0.03"
src = open('train4.py').read().split('if os.path.exists(out) and')[0]
exec(src)
z = np.load('ck/start10_112.npz'); Pi = load_into(z, P0); Pi['c'] = cc
for kk in ("fv", "ft"): Pi[kk] = 1e-3 * np.random.default_rng(7).choice([-1., 1.], np.shape(Pi[kk])) * (1 + 0.5 * np.random.default_rng(8).random(np.shape(Pi[kk])))
th = ravel_pytree({k: jnp.asarray(Pi[k], float) for k in P0})[0]
key = jax.random.key(3); x = jax.random.uniform(key, (chains, 21)) * C.L; step = 0.1 * C.L; lp = LP_b(th, x)
for _ in range(40): x, lp, key, a = sweep(th, x, lp, key, step)
xs = []
for d in range(draws):
    for _ in range(thin): x, lp, key, a = sweep(th, x, lp, key, step)
    xs.append(np.asarray(x))
X = np.stack(xs, 1).reshape(-1, 21)
dt, q, E = sr_step(th, X, chains)
dt = dt * np.asarray(MASK)
print('E', E.mean(), 'q', q, SRINFO)
print('max|dt|', np.abs(dt).max())
for nme in sorted(set(NAMES)):
    m = NAMES == nme; print(nme, 'n', m.sum(), 'maxdt', np.abs(dt[m]).max(), 'val', np.abs(np.asarray(th)[m]).max())
lp0 = np.asarray(LP_b(th, X))
for al in (1.0, 0.25, 0.03, 0.007, 0.001, 1e-4):
    lp2 = np.asarray(LP_b(th + al * jnp.asarray(dt), X)); E2, _ = E_b(th + al * jnp.asarray(dt), X)
    d = lp2 - lp0
    print(al, 'dlp std', np.std(d), 'dlp max', np.abs(d).max(), 'E', np.mean(E2), 'sdE', np.std(E2))
np.savez('/tmp/dbg5.npz', dt=dt, X=X, th=np.asarray(th))
