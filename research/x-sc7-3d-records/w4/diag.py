import os, sys, numpy as np
ckf = sys.argv[1]
sys.argv = ['x', '10', '/tmp/none.npz', '0', 'ci/ci_rs10.npz', '112']
src = open('train3.py').read().split('# state')[0]
exec(src)
z = np.load(ckf); Pi = load_into(z, P0); Pi['c'] = cc
if 'cs_c' in z.files: Pi['c'] = z['cs_c']
th = ravel_pytree({k: jnp.asarray(Pi[k], float) for k in P0})[0]
leaves = jax.tree_util.tree_flatten_with_path({k: jnp.asarray(v, float) for k, v in P0.items()})[0]
names = []
for path, leaf in leaves: names += [str(path[0].key)] * int(np.size(leaf))
key = jax.random.key(3); x = jax.random.uniform(key, (chains, 21)) * C.L; step = 0.1 * C.L; lp = LP_b(th, x)
for _ in range(80): x, lp, key, a = sweep(th, x, lp, key, step)
xs = []
for d in range(8):
    for _ in range(3): x, lp, key, a = sweep(th, x, lp, key, step)
    xs.append(np.asarray(x))
X = np.stack(xs, 1).reshape(-1, 21)
E, _ = E_b(th, X); O = np.asarray(O_b(th, X)); Oc = O - O.mean(0); sc = Oc.std(0)
print('E', E.mean(), 'sd', E.std(), 'q99 |E-med|', np.quantile(np.abs(E - np.median(E)), 0.99), 'max', np.abs(E).max())
for nm in sorted(set(names)):
    ix = [i for i, n in enumerate(names) if n == nm]
    print(nm, 'stdO', np.array2string(sc[ix], precision=2), 'val', np.array2string(np.asarray(th)[ix], precision=3))
