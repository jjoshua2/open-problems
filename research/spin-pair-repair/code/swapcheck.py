"""Check stored swap ratios of an rw file against recomputation with particle-indexed swaps (read-only)."""
import sys, numpy as np, jax, jax.numpy as jnp, core, feats as FT
name, path, k = sys.argv[1], sys.argv[2], int(sys.argv[3])
z = np.load(path); d = int(z['done']); n = core.instance(name)['n_sites']; m = n // 2
I, J = z['I'], z['J']; nsw = len(I)
inst, f, par = core.load(name)
def sw(x, flat):
    xr = x.reshape(n, 2) if not flat else x
    y = jnp.repeat(x.reshape(1, n, 2), nsw, 0); r = jnp.arange(nsw)
    if flat:  # old buggy indexing: flat array indexed by particle number
        xf = x.reshape(-1); yf = jnp.repeat(xf[None], nsw, 0)
        return yf.at[r, I].set(xf[J]).at[r, J].set(xf[I])
    return y.at[r, I].set(xr[J]).at[r, J].set(xr[I])
rng = np.random.default_rng(1); pick = np.sort(rng.choice(d, k, replace=False))
res = []
for c in pick:
    x = jnp.asarray(z['x'][c].reshape(-1)); s0 = f(par, x[None])[0][0]; l0 = f(par, x[None])[1][0]
    row = []
    for flat in [False, True]:
        y = sw(x, flat); s, l = f(par, y.reshape(nsw, -1))
        rat = np.asarray(s) * float(s0) * np.exp(np.asarray(l) - float(l0))
        row.append(m - rat.sum() * m * m / nsw)
    stored = m - z['ssw'][c] * z['s0'][c] * np.exp(z['lsw'][c] - z['l0'][c])
    stored = stored.sum() * m * m / nsw
    res.append((c, stored, row[0], row[1]))
res = np.array(res)
print(name, 'done', d, 'checked', k)
print(' stored mean %.3f  recomputed particle-indexed mean %.3f  flat-indexed mean %.3f' % (res[:, 1].mean(), res[:, 2].mean(), res[:, 3].mean()))
print(' max |stored - particle| %.2e   max |stored - flat| %.2e' % (np.abs(res[:, 1] - res[:, 2]).max(), np.abs(res[:, 1] - res[:, 3]).max()))
