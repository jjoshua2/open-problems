"""Compare library variants with JAX, one configuration per call. usage: libcmp.py lib.so"""
import ctypes, sys, resource, numpy as np, jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, state
p = dict(np.load("state.npz")); N = 256
f = jax.jit(state.build({"n_sites": N})); pp = {k: jnp.asarray(v) for k, v in p.items()}
z = np.load("source_ss16_v1.npz")
X = [np.array(z["x"][0], np.int8)]; r = np.random.default_rng(1)
for _ in range(200):
    y = X[-1].copy(); u, d = r.choice(np.nonzero(y > 0)[0]), r.choice(np.nonzero(y < 0)[0]); y[u], y[d] = -1, 1; X.append(y)
A = np.array(X)
rr = np.random.default_rng(5); R = np.array([rr.permutation(np.repeat([1, -1], N // 2)) for _ in range(40)], np.int8)
lj = lambda M: np.array([float(np.asarray(f(pp, jnp.asarray(y[None]))).real[0]) for y in M])
JA, JR = lj(A), lj(R)
D = ctypes.CDLL(sys.argv[1]); print(sys.argv[1], "init", D.qmbl_init(b"state.bin")); P = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def one(y):
    re, im = np.empty(1), np.empty(1); D.logpsi(P(np.ascontiguousarray(y[None])), 1, N, P(re), P(im)); return re[0]
ch = np.array([one(y) for y in A])
rd = np.array([one(y) for y in R])
rb, ib = np.empty(len(A)), np.empty(len(A)); D.logpsi(P(np.ascontiguousarray(A)), len(A), N, P(rb), P(ib))
print("  walk, one call each: max", np.abs(ch - JA).max(), "median", np.median(np.abs(ch - JA)))
print("  random, one call each: max", np.abs(rd - JR).max(), "median", np.median(np.abs(rd - JR)))
print("  walk as one batch: max", np.abs(rb - JA).max(), "median", np.median(np.abs(rb - JA)))
print("  peak rss MB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
