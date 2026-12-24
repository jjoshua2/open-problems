import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
rs=10.; C = p.Cell(rs)
rng = np.random.default_rng(3)
def lpdet(z):
    s, l = p.single_det(C, z.reshape(7, 3)); return l
X = rng.random((32, 21)) * C.L
T = []
for z in X:
    g = jax.grad(lpdet)(z); H = jax.hessian(lpdet)(z); T.append(float(-C.K * (jnp.trace(H) + (g*g).sum())))
T = np.array(T); print("det kinetic uHa/e mean", T.mean(), "std", T.std(), "expected", 3 * (2*np.pi/(C.L*rs))**2 / 7 * 1e6)
# jastrow only
P = p.init()
def lj(z): return p.logU(C, P, z.reshape(7, 3))
for z in X[:3]:
    g = jax.grad(lj)(z); H = jax.hessian(lj)(z); print("U lap", float(jnp.trace(H)), "g2", float((g*g).sum()))
# full with cusp off
import copy
print("cusp", C.cusp)
