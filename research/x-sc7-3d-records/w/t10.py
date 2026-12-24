import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
C = p.Cell(10.); P = p.init()
def kin(f, z):
    g = jax.grad(f)(z); H = jax.hessian(f)(z); return float(-C.K * (jnp.trace(H) + (g*g).sum())), float(-C.K * jnp.trace(H)), float(-C.K*(g*g).sum())
lf = lambda z: p.logpsi(C, P, z.reshape(7, 3)).real
rng = np.random.default_rng(3)
X = rng.random((16, 21)) * C.L
for z in X[:6]:
    print("uniform", ["%.0f" % v for v in kin(lf, z)], "V %.0f" % float(p.potential(C, z.reshape(7, 3))), "lp %.2f" % float(lf(z)))
# optimize positions to maximize logpsi by gradient ascent
z = jnp.asarray(X[0])
g = jax.jit(jax.grad(lf))
for i in range(300):
    z = z + 0.002 * g(z)
print("ascent lp", float(lf(z)), ["%.0f" % v for v in kin(lf, z)], "V %.0f" % float(p.potential(C, z.reshape(7, 3))))
y = np.asarray(z).reshape(7, 3); d = y[:, None] - y[None]; d -= C.L*np.round(d/C.L); r = np.sqrt((d**2).sum(-1)) + np.eye(7)*99
print("min dist", r.min())
