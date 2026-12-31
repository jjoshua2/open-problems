"""Files of an entry: state.npz (JAX), state.bin (C++), configs.npz (16 configurations with their log psi, for logpsi-check), and a comparison of the two codes.
<verifier's python> make_entry.py state.npz numbers.json folder"""
import ctypes, json, os, sys, numpy as np, sum2, state
import jax; jax.config.update("jax_enable_x64", True); import jax.numpy as jnp
c, G, x0 = sum2.load(sys.argv[1]); r = json.load(open(sys.argv[2])); out = sys.argv[3]; os.makedirs(out, exist_ok=True); N = c.N; tw = [float(r[k]) for k in ("t", "m", "q", "s", "w", "k")]; b = np.stack([c.bi, c.bj], 1); K = np.zeros((N, N)); np.add.at(K, (c.bi, c.bj), c.J); K = K + K.T
f = c.f / np.abs(c.f).max(); p = {a: jnp.asarray(v) for a, v in dict(f=f, K=K, G=G.astype(np.int32), **dict(zip("tmqswk", tw))).items()}; np.savez_compressed(out + "/state.npz", **p)
np.concatenate([[N, len(b)], tw, f.ravel(), np.column_stack([b, c.J]).ravel(), [len(G)], G.ravel()]).astype(np.float64).tofile(out + "/state.bin"); q = np.random.default_rng(9); x = np.concatenate([x0[:8], c.start(8, 9)]).astype(np.int8); fn = jax.jit(state.build({"n_sites": N})); l = np.asarray(fn(p, jnp.asarray(x))); np.savez(out + "/configs.npz", x=x, logpsi=l)
D = sum2._s; print("init", D.qmbl_init((out + "/state.bin").encode())); re, im = sum2.logpsi(x); print("JAX against C++ on 16 configurations: %.1e, signs %.1e" % (abs(re - l.real).max(), abs(np.exp(1j * im) - np.exp(1j * l.imag)).max()))
def exchange(y): y = y.copy(); i, j = q.choice(np.nonzero(y > 0)[0]), q.choice(np.nonzero(y < 0)[0]); y[i], y[j] = -1, 1; return y
# Metropolis walks through the library's memory: proposals, then local-energy batches, each against JAX from scratch
y = x.copy(); l = sum2.logpsi(y)[0]; worst = []; sign = 0
for s in range(40):
    z = np.array([exchange(v) for v in y]); a = sum2.logpsi(z); e = np.asarray(fn(p, jnp.asarray(z))); worst.append(abs(a[0] - e.real).max()); sign += int((abs(np.exp(1j * a[1]) - np.exp(1j * e.imag)) > .1).sum()); ok = q.random(len(y)) < np.exp(np.minimum(0, 2 * (a[0] - l))); y[ok] = z[ok]; l = np.where(ok, a[0], l)
print("walk, 40 steps of 16 chains: median difference %.1e, largest %.1e, wrong signs %d" % (np.median(worst), max(worst), sign))
z = np.concatenate([[np.where(np.arange(N) == i, v[j], np.where(np.arange(N) == j, v[i], v)) for i, j in b if v[i] != v[j]] for v in y[:4]]).astype(np.int8); a = sum2.logpsi(z); e = np.concatenate([np.asarray(fn(p, jnp.asarray(w))) for w in np.array_split(z, max(8, len(z) * N * N // 4000000 + 1))]); print("local-energy batches, %d rows: median %.1e, largest %.1e, wrong signs %d" % (len(z), np.median(abs(a[0] - e.real)), abs(a[0] - e.real).max(), int((abs(np.exp(1j * a[1]) - np.exp(1j * e.imag)) > .1).sum())))
