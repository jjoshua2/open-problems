import os, sys, numpy as np
sys.argv = ['x', '10', '/tmp/none.npz', '0', 'ci/ci_rs10.npz', '112']
src = open('train3.py').read().split('# state')[0]
exec(src)
z = np.load('ck/cij112.npz'); Pi = load_into(z, P0); Pi['c'] = cc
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
E, _ = E_b(th, X); O = np.asarray(O_b(th, X))
rng = np.random.default_rng(0); u = rng.normal(size=X.shape); u /= np.sqrt((u * u).sum(1))[:, None]; h = 1e-3
dO = (np.asarray(O_b(th, X + h * u)) - np.asarray(O_b(th, X - h * u))) / (2 * h)
act = [i for i in range(len(names)) if MASK[i] > 0 and names[i] != 'c']
Oc = O[:, act] - O[:, act].mean(0); sc = Oc.std(0)
print('active', len(act), 'sc', np.array2string(sc, precision=3))
Ec = E - E.mean()
f = Oc.T @ Ec / len(X)
S = Oc.T @ Oc / len(X)
G = C.K * dO[:, act].T @ dO[:, act] / len(X)
# gradient descent direction in param space: -S^-1 f (energy gradient), SR: -(G+..)^-1 f
ev = np.linalg.eigvalsh(S / np.sqrt(np.outer(np.diag(S), np.diag(S))))
print('corr eig of S', np.array2string(ev, precision=3))

def trial(dt, label):
    dfull = np.zeros(len(names)); dfull[act] = dt
    q = np.sqrt(max(dt @ S @ dt, 0))
    out = []
    lp1 = np.asarray(LP_b(th, X))
    for alpha in (0.0003, 0.001, 0.003, 0.01, 0.03, 0.1):
        E2, _ = E_b(th + alpha * jnp.asarray(dfull), X)
        lp2 = np.asarray(LP_b(th + alpha * jnp.asarray(dfull), X))
        out.append((alpha, round(float(E2.mean()), 1), round(float(E2.std()), 0), round(float(np.std(lp2 - lp1)), 4)))
    print(label, 'q', round(q, 3), 'max|dt|', round(float(np.abs(dt).max()), 3), out)
print('E0', E.mean())
# plain SR solve with eigenvalue truncation of the correlation-scaled matrix
for dm in (0.05, 0.5):
    A = G + dm * C.K * S
    dd = np.sqrt(np.diag(A))
    l, Q = np.linalg.eigh(A / dd[:, None] / dd)
    y = Q.T @ (f / dd)
    for cut in (1e-7, 1e-4, 1e-3, 1e-2, 3e-2):
        inv = np.where(l > cut * l.max(), 1 / np.maximum(l, 1e-300), 0)
        dt = -(Q @ (y * inv)) / dd
        trial(dt, f'damp {dm} cut {cut}')
# scaled
Os = Oc / sc; Ss = Os.T @ Os / len(X); Gs = C.K * (dO[:, act] / sc).T @ (dO[:, act] / sc) / len(X); fs = f / sc
for dm in (0.05,):
    A = Gs + dm * C.K * Ss
    l, Q = np.linalg.eigh(A); y = Q.T @ fs
    for cut in (1e-7, 1e-3, 1e-2, 3e-2):
        inv = np.where(l > cut * l.max(), 1 / np.maximum(l, 1e-300), 0)
        dt = -(Q @ (y * inv)) / sc
        trial(dt, f'scaled damp {dm} cut {cut}')
