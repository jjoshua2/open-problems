import os, sys, numpy as np
sys.argv = ['x', '10', '/tmp/none.npz', '0', 'ci/ci_rs10.npz', '112']
src = open('train3.py').read().split('# state')[0]
exec(src)
z = np.load('ck/cij112.npz'); Pi = load_into(z, P0); Pi['c'] = cc
th = ravel_pytree({k: jnp.asarray(Pi[k], float) for k in P0})[0]
key = jax.random.key(3); x = jax.random.uniform(key, (chains, 21)) * C.L; step = 0.1 * C.L; lp = LP_b(th, x)
for _ in range(60): x, lp, key, a = sweep(th, x, lp, key, step)
xs = []
for d in range(draws):
    for _ in range(thin): x, lp, key, a = sweep(th, x, lp, key, step)
    xs.append(np.asarray(x))
X = np.stack(xs, 1).reshape(-1, 21)
E, _ = E_b(th, X); O = np.asarray(O_b(th, X))
print('E', E.mean(), E.std(), 'finite', np.isfinite(E).all(), 'O finite', np.isfinite(O).all())
names = []
for k, v in zip(ravel_pytree({k: jnp.asarray(v, float) for k, v in P0.items()})[1](np.arange(len(flat0))), flat0): pass
leaves, treedef = jax.tree_util.tree_flatten({k: jnp.asarray(v, float) for k, v in P0.items()})
names = []
for (path, leaf) in jax.tree_util.tree_flatten_with_path({k: jnp.asarray(v, float) for k, v in P0.items()})[0]: names += [str(path[0].key)] * int(np.size(leaf))
Oc = O - O.mean(0); sc = Oc.std(0)
for i, nme in enumerate(names):
    if i < len(names): pass
print(' '.join(f'{n}:{s:.2e}' for n, s in zip(names, sc)))
bad = np.where(~np.isfinite(E))[0]; print('bad', len(bad))
dt, q, E2 = sr_step(th, X, chains)
print('q', q)
print(' '.join(f'{n}:{d:.2e}' for n, d in zip(names, dt)))
