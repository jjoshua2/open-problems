import sys, time, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
rs = 10.0; C = p.Cell(rs); P = p.init()
rng = np.random.default_rng(1); x = rng.random((7, 3)) * C.L
loc = p.make_local(C)
fb = jax.jit(jax.vmap(loc, (None, 0)))
X = rng.random((256, 21)) * C.L
t = time.time(); E, lp = fb(P, X); E.block_until_ready(); print("batch compile", time.time() - t)
t = time.time(); E, lp = fb(P, X); E.block_until_ready(); print("batch 256 s", time.time() - t, "E mean uHa/e", np.mean(E.real), "imag max", np.abs(E.imag).max())
def check(P, z):
    lpsi = lambda z: p.logpsi(C, P, z.reshape(7, 3)).real
    h = 1e-4
    lap_fd = sum((lpsi(z + h * np.eye(21)[i]) + lpsi(z - h * np.eye(21)[i]) - 2 * lpsi(z)) / h**2 for i in range(21))
    gf = np.array([(lpsi(z + h * np.eye(21)[i]) - lpsi(z - h * np.eye(21)[i])) / (2 * h) for i in range(21)])
    print("lap", float(jnp.trace(jax.hessian(lpsi)(z))), float(lap_fd), "grad err", np.abs(gf - np.array(jax.grad(lpsi)(z))).max())
check(P, x.ravel())
P2 = {k: rng.normal(size=np.shape(v)) * 0.1 for k, v in P.items()}
check(P2, x.ravel())
# potential check vs Ewald
import itertools
from scipy.special import erfc
print("verr", C.verr)
