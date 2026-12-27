"""python make_entry.py cell      writes entry/<cell>/ with state.npz (JAX), state.bin (C++) and configs.npz (16 configurations with their log psi, for logpsi-check), and compares the two codes"""
import ctypes, os, sys, numpy as np, hosts
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, state
here = hosts.here; name = sys.argv[1]; c, x0, tw, _ = hosts.cell(name); out = f"{here}/entry/{name}"; os.makedirs(out, exist_ok=True); N = c.N; b = np.stack([c.bi, c.bj], 1); K = np.zeros((N, N)); np.add.at(K, (b[:, 0], b[:, 1]), c.J); K = K + K.T; t, m, q, s, w, _, _, k = tw
p = {a: jnp.asarray(v) for a, v in dict(f=c.f, K=K, t=t, m=m, q=q, s=s, w=w, k=k).items()}; np.savez_compressed(out + "/state.npz", **p); np.concatenate([[N, len(b), t, m, q, s, w, k], c.f.ravel(), np.column_stack([b, c.J]).ravel()]).astype(np.float64).tofile(out + "/state.bin")
r = np.random.default_rng(9); x = np.concatenate([x0[:8], c.start(8, 9)]).astype(np.int8); x = np.concatenate([x, x[:4]])
for y in x[16:]: i, j = r.choice(np.nonzero(y > 0)[0]), r.choice(np.nonzero(y < 0)[0]); y[i], y[j] = -1, 1      # one exchange away from the first four, to reach the update path
f = jax.jit(state.build({"n_sites": N})); l = np.asarray(f(p, jnp.asarray(x))); np.savez(out + "/configs.npz", x=x[:16], logpsi=l[:16]); D = ctypes.CDLL(here + "/libfast.so"); print("init", D.qmbl_init((out + "/state.bin").encode())); P = lambda a: a.ctypes.data_as(ctypes.c_void_p); re, im = np.empty(20), np.empty(20)
D.logpsi(P(np.ascontiguousarray(x)), 20, N, P(re), P(im)); print(name, "JAX against C++:", abs(re - l.real).max(), abs(np.exp(1j * im) - np.exp(1j * l.imag)).max())
X = [x0[0].astype(np.int8)]
for _ in range(60): y = X[-1].copy(); i, j = r.choice(np.nonzero(y > 0)[0]), r.choice(np.nonzero(y < 0)[0]); y[i], y[j] = -1, 1; X.append(y)
A = np.array(X); u, v = np.empty(1), np.empty(1); a = []      # a walk, one configuration per call (memory path)
for y in A: D.logpsi(P(y), 1, N, P(u), P(v)); a.append(u[0] + 1j * v[0])
a = np.array(a); l = np.concatenate([np.asarray(f(p, jnp.asarray(z))) for z in np.array_split(A, 4)]); e = abs(a.real - l.real); print("walk of 60 exchanges: median, largest difference", np.median(e), e.max(), "sign differences", int((abs(np.exp(1j * a.imag) - np.exp(1j * l.imag)) > .1).sum()))
