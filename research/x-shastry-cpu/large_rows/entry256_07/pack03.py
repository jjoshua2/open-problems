"""Regenerate configs.npz for POLY = 0.3 and compare JAX with C++, one configuration per call."""
import ctypes, resource, numpy as np, jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, state
print("POLY", state.POLY)
p = dict(np.load("state.npz")); N = 256
f = jax.jit(state.build({"n_sites": N})); pp = {k: jnp.asarray(v) for k, v in p.items()}
z = np.load("source_ss16_v1.npz")
r = np.random.default_rng(9)
C = np.concatenate([z["x"][:8], [r.permutation(np.repeat([1, -1], N // 2)) for _ in range(8)]]).astype(np.int8)
lc = np.array([complex(np.asarray(f(pp, jnp.asarray(y[None])))[0]) for y in C])
np.savez("configs.npz", x=C, logpsi=lc)
X = [np.array(z["x"][0], np.int8)]; r = np.random.default_rng(1)
for _ in range(200):
    y = X[-1].copy(); u, d = r.choice(np.nonzero(y > 0)[0]), r.choice(np.nonzero(y < 0)[0]); y[u], y[d] = -1, 1; X.append(y)
A = np.array(X)
rr = np.random.default_rng(5); R = np.array([rr.permutation(np.repeat([1, -1], N // 2)) for _ in range(40)], np.int8)
D = ctypes.CDLL("./libfast.so"); print("init", D.qmbl_init(b"state.bin")); P = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def cpp(y):
    re, im = np.empty(1), np.empty(1); D.logpsi(P(np.ascontiguousarray(y[None])), 1, N, P(re), P(im)); return re[0] + 1j * im[0]
def cmp(M, label):
    a = np.array([cpp(y) for y in M]); j = np.array([complex(np.asarray(f(pp, jnp.asarray(y[None])))[0]) for y in M])
    ph = np.abs(np.angle(np.exp(1j * (a.imag - j.imag))))
    print(label, "max |d log|psi||", np.abs(a.real - j.real).max(), "median", np.median(np.abs(a.real - j.real)), "phase", ph.max())
cmp(A, "walk of 200 exchanges, one call each:")
cmp(R, "40 random configurations:")
cmp(C, "configs.npz rows:")
rb, ib = np.empty(len(A)), np.empty(len(A)); D.logpsi(P(np.ascontiguousarray(A)), len(A), N, P(rb), P(ib))
j = np.array([float(np.asarray(f(pp, jnp.asarray(y[None]))).real[0]) for y in A])
print("walk as one batch: max", np.abs(rb - j).max())
print("peak rss MB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
