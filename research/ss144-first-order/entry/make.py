import ctypes, os, sys, time, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [here, os.path.join(here, "..", "code")]
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, cells, state
z = np.load(os.path.join(here, "..", "host.npz")); L, M, b, J = cells.cell(str(z["name"])); N = L * M; b = np.array(b); J = np.asarray(J, float)
K = np.zeros((N, N)); np.add.at(K, (b[:, 0], b[:, 1]), J); K = K + K.T
t, m, q = 0.3, -54.35266736029199, 18.607701904845623
p = {k: jnp.asarray(v) for k, v in dict(f=z["f"], K=K, t=t, m=m, q=q).items()}
np.savez(here + "/state.npz", **p)
np.concatenate([[N, len(b), t, m, q, 0, 0, 0], z["f"].ravel(), np.column_stack([b, J]).ravel()]).astype(np.float64).tofile(here + "/state.bin")
fn = jax.jit(state.build({"n_sites": N}))
d = np.load(os.path.join(here, "..", "runs", "direct_s301.npz"))["xs"]
r = np.random.default_rng(9)
X = np.concatenate([d[:16, 0], [r.permutation(np.repeat([1, -1], N // 2)) for _ in range(16)]]).astype(np.int8)
l = np.asarray(fn(p, jnp.asarray(X)))
np.savez(here + "/configs.npz", x=X[:16], logpsi=l[:16])
D = ctypes.CDLL(here + "/libfast.so"); print("init", D.qmbl_init((here + "/state.bin").encode()))
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def cpp(A):
    A = np.ascontiguousarray(A, np.int8); re, im = np.empty(len(A)), np.empty(len(A)); D.logpsi(P_(A), len(A), N, P_(re), P_(im)); return re + 1j * im
def cmp(name, A, c):
    j = np.asarray(fn(p, jnp.asarray(A))); print(name, "max", np.abs(c.real - j.real).max(), "sign diffs", int((np.abs(np.exp(1j*c.imag) - np.exp(1j*j.imag)) > .1).sum()))
cmp("batch", X, cpp(X))
# local-energy style group
x0 = X[0]; G = [x0]
for i, j in b:
    if x0[i] != x0[j]:
        y = x0.copy(); y[i], y[j] = x0[j], x0[i]; G.append(y)
G = np.array(G); cmp("energy group", G, cpp(G))
# chain of proposals
Y = X.copy(); acc = []
for s in range(100):
    Z = Y.copy()
    for k in range(len(Z)):
        i, j = b[r.integers(len(b))]
        Z[k, i], Z[k, j] = Y[k, j], Y[k, i]
    c = cpp(Z)
    if s % 20 == 0: cmp(f"chain step {s}", Z, c)
    Y = Z
# timing
big = np.concatenate([d[:, 0]] * 64).astype(np.int8)[:4096]
cpp(big); Z = big.copy()
for k in range(len(Z)):
    i, j = b[r.integers(len(b))]; Z[k, i], Z[k, j] = big[k, j], big[k, i]
t0 = time.time(); cpp(Z); print("4096 proposals s", time.time() - t0)
t0 = time.time(); cpp(np.concatenate([G]*10)); print("10 energy groups s", time.time() - t0)
