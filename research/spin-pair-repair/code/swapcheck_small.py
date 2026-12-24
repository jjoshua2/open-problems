"""Small read-only swap-index check: stored swap ratios of an rw file vs recomputation with particle-indexed and flat-indexed swaps."""
import sys, time, numpy as np, jax, jax.numpy as jnp, core
name, path, k = sys.argv[1], sys.argv[2], int(sys.argv[3])
z = np.load(path); d = int(z['done']); n = core.instance(name)['n_sites']; m = n // 2
I, J = z['I'], z['J']; nsw = len(I)
inst, f, par = core.load(name); f = jax.jit(f)
def sw(x, flat):
    xr = x.reshape(n, 2)
    if flat:
        xf = x.reshape(-1); yf = jnp.repeat(xf[None], nsw, 0); r = jnp.arange(nsw)
        return yf.at[r, I].set(xf[J]).at[r, J].set(xf[I])
    y = jnp.repeat(xr[None], nsw, 0); r = jnp.arange(nsw)
    return y.at[r, I].set(xr[J]).at[r, J].set(xr[I]).reshape(nsw, -1)
rng = np.random.default_rng(1); pick = np.sort(rng.choice(d, k, replace=False))
res = []
for c in pick:
    t = time.time(); x = jnp.asarray(z['x'][c].reshape(-1)); s0, l0 = f(par, x[None]); s0 = float(s0[0]); l0 = float(l0[0])
    row = []
    for flat in [False, True]:
        s, l = f(par, sw(x, flat)); rat = np.asarray(s) * s0 * np.exp(np.asarray(l) - l0)
        row.append(m - rat.sum() * m * m / nsw)
    stored = m - (z['ssw'][c] * z['s0'][c] * np.exp(z['lsw'][c] - z['l0'][c])).sum() * m * m / nsw
    res.append((c, stored, row[0], row[1]))
    print('cfg', c, 'stored %.4f particle %.4f flat %.4f (%.0fs)' % (stored, row[0], row[1], time.time() - t), flush=True)
res = np.array(res)
print(name, 'done', d, 'checked', k)
print(' stored mean %.3f  recomputed particle-indexed mean %.3f  flat-indexed mean %.3f' % (res[:, 1].mean(), res[:, 2].mean(), res[:, 3].mean()))
print(' max |stored - particle| %.2e   max |stored - flat| %.2e' % (np.abs(res[:, 1] - res[:, 2]).max(), np.abs(res[:, 1] - res[:, 3]).max()))
