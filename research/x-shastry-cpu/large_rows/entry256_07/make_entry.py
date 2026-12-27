"""Write state.npz (JAX), state.bin (C++) and configs.npz for the 16x16 J=0.7 second-order state, and compare JAX with C++."""
import ctypes, sys, numpy as np
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, cells, state
z = np.load("source_ss16_v1.npz"); L, M, b, J = cells.cell(str(z["name"])); N = L * M; b = np.array(b); K = np.zeros((N, N)); np.add.at(K, (b[:, 0], b[:, 1]), J); K = K + K.T; t, m, q, s, w, _, _, k = z["tw"]
p = {a: jnp.asarray(v) for a, v in dict(f=z["f"], K=K, t=t, m=m, q=q, s=s, w=w, k=k).items()}; np.savez("state.npz", **p)
np.concatenate([[N, len(b), t, m, q, s, w, k], z["f"].ravel(), np.column_stack([b, J]).ravel()]).astype(np.float64).tofile("state.bin")
r = np.random.default_rng(9); x = np.concatenate([z["x"][:8], [r.permutation(np.repeat([1, -1], N // 2)) for _ in range(8)]]).astype(np.int8); x = np.concatenate([x, x[:4]])
i = np.nonzero(x[16] != x[16][0])[0][0]; x[16:, [i, 0]] = x[16:, [0, i]]
f = state.build({"n_sites": N})
l = np.asarray(f(p, jnp.asarray(x))); np.savez("configs.npz", x=x[:16], logpsi=l[:16])
D = ctypes.CDLL("./libfast.so"); print("init", D.qmbl_init(b"state.bin")); P = lambda a: a.ctypes.data_as(ctypes.c_void_p); re, im = np.empty(20), np.empty(20)
D.logpsi(P(np.ascontiguousarray(x)), 20, N, P(re), P(im)); print(str(z["name"]), "JAX against C++ batch:", abs(re - l.real).max(), "phase", abs(np.exp(1j * im) - np.exp(1j * l.imag)).max())
X = [np.array(z["x"][0], np.int8)]; r = np.random.default_rng(1)
for _ in range(200):
    y = X[-1].copy(); u, d = r.choice(np.nonzero(y > 0)[0]), r.choice(np.nonzero(y < 0)[0]); y[u], y[d] = -1, 1; X.append(y)
A = np.array(X); re2, im2 = np.empty(1), np.empty(1); a = []
for y in A: D.logpsi(P(y), 1, N, P(re2), P(im2)); a.append(re2[0] + 1j * im2[0])
a = np.array(a); l = np.concatenate([np.asarray(f(p, jnp.asarray(A[j:j + 67]))) for j in range(0, 201, 67)]); e = abs(a.real - l.real)
print("chain of 200 exchanges: median, largest difference", np.median(e), e.max(), "sign differences", int((abs(np.exp(1j * a.imag) - np.exp(1j * l.imag)) > .1).sum()))
