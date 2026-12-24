import numpy as np, jax, jax.numpy as jnp, core
name = 'square_26_P_13_13_10'
inst, f, par = core.load(name); rs = 10.0; n = 26; m = 13
P = {k: np.array(v) for k, v in par.items()}
Q = dict(P); Q['u_par'] = P['u_anti'].copy()
Q = {k: jnp.asarray(v) for k, v in Q.items()}
z = np.load('../out/s2_26_10_big.npz'); X = z['x'][:40].astype(float)
I, J = [a.ravel() for a in np.meshgrid(np.arange(m), np.arange(m, n), indexing='ij')]
L = np.sqrt(np.pi * n) * rs
for c, x in enumerate(X):
    s0, l0 = [np.asarray(v)[0] for v in f(Q, jnp.asarray((x * rs).reshape(1, -1)))]
    Y = np.repeat(x[None], len(I), 0); r = np.arange(len(I))
    Y[r, I] = x[J]; Y[r, J] = x[I]
    s, l = [np.asarray(v) for v in f(Q, jnp.asarray((Y * rs).reshape(len(I), -1)))]
    rat = s * s0 * np.exp(l - l0)
    d = x[:, None] - x[None]; d -= np.round(d)
    dist = np.sqrt((d ** 2).sum(-1)) * rs
    par_d = np.min([dist[i, j] for i in range(n) for j in range(i + 1, n) if (i < m) == (j < m)])
    if c < 8 or np.abs(rat).max() > 1e3:
        print(c, 'l0 %.2f' % l0, 'S2 %.3g' % (m - rat.sum()), 'max|rat| %.3g' % np.abs(rat).max(), 'min parallel dist/rs %.4f' % (par_d / rs), 'min any dist', dist[np.triu_indices(n, 1)].min())
