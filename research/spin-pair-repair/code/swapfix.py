"""Recompute swap ratios and swapped-config features for an rw file (fixes flat-index swap bug in the first rw.py version)."""
import sys, os, time, numpy as np, jax, jax.numpy as jnp, core, feats as FT
name, path = sys.argv[1], sys.argv[2]
z = dict(np.load(path)); d = int(z['done'])
inst, f, par = core.load(name); n = inst['n_sites']; m = n // 2
I, J = z['I'], z['J']; nsw = len(I)
feats, fnames = FT.make_feats(n, float(inst['params']['rs']))
def swapped(x):
    y = jnp.repeat(x.reshape(1, n, 2), nsw, 0); r = jnp.arange(nsw)
    return y.at[r, I].set(x.reshape(n, 2)[J]).at[r, J].set(x.reshape(n, 2)[I])
swf = jax.jit(lambda x: (lambda y: (f(par, y.reshape(nsw, -1)), jax.vmap(feats)(y)))(swapped(x)))
S = np.array(z['ssw']); L = np.array(z['lsw']); FS = np.array(z['Fsw'])
t0 = time.time()
for c in range(d):
    (s, l), F = swf(jnp.asarray(z['x'][c].reshape(-1)))
    S[c] = np.asarray(s); L[c] = np.asarray(l); FS[c] = np.asarray(F)
    if c % 256 == 0: print(name, c, d, round(time.time() - t0), flush=True)
z['ssw'], z['lsw'], z['Fsw'] = S, L, FS; z['swapfix'] = np.array(1)
np.savez(path + '.tmp.npz', **z); os.replace(path + '.tmp.npz', path)
print('fixed', path, flush=True)
