import ctypes, numpy as np, jax, sys
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, state
p = dict(np.load("state.npz")); N = 144
f = state.build({"n_sites": N})
r = np.random.default_rng(3)
X = np.array([r.permutation(np.repeat([1, -1], N // 2)) for _ in range(64)], np.int8)
# polynomial branch configs: include samples from direct run
d = np.load("../../../../diag/dir_c0_s11.npz")
X = np.concatenate([X, d["X"][:64].astype(np.int8)])
pp = {k: jnp.asarray(v) for k, v in p.items()}
l = np.asarray(f(pp, jnp.asarray(X)))
D = ctypes.CDLL("./libfast.so"); print("init", D.qmbl_init(b"state.bin"))
P = lambda a: a.ctypes.data_as(ctypes.c_void_p)
re, im = np.empty(len(X)), np.empty(len(X))
D.logpsi(P(np.ascontiguousarray(X)), len(X), N, P(re), P(im))
print("batch JAX vs C++", np.abs(re - l.real).max(), "phase", np.abs(np.exp(1j*im) - np.exp(1j*l.imag)).max())
# chain path
Y = [X[0].copy()]; rr = np.random.default_rng(1)
for _ in range(300):
    y = Y[-1].copy(); u, dd = rr.choice(np.nonzero(y > 0)[0]), rr.choice(np.nonzero(y < 0)[0]); y[u], y[dd] = -1, 1; Y.append(y)
A = np.array(Y); out = []
r1, i1 = np.empty(1), np.empty(1)
for y in A:
    D.logpsi(P(y), 1, N, P(r1), P(i1)); out.append(r1[0])
lj = np.asarray(f(pp, jnp.asarray(A))).real
print("chain median/max diff", np.median(np.abs(np.array(out) - lj)), np.abs(np.array(out) - lj).max())
np.savez("configs.npz", x=X[:16], logpsi=l[:16])
