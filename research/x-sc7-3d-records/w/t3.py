import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
C = p.Cell(10.); P = p.init()
rng = np.random.default_rng(3); x = rng.random((7, 3)) * C.L; z = x.ravel()
f = lambda z: p.logpsi(C, P, z.reshape(7, 3))
lp = f(z); print("lp", lp)
g = jax.grad(lambda q: f(q).real)(z); H = jax.hessian(lambda q: f(q).real)(z)
lap = jnp.trace(H); print("lap", lap, "g2", (g*g).sum(), "T", -C.K*(lap + (g*g).sum()))
# psi itself
psi = lambda q: jnp.exp(f(q).real) * jnp.where(f(q).imag != 0, -1., 1.)
gp = jax.grad(psi)(z); Hp = jax.hessian(psi)(z); print("lap psi/psi", jnp.trace(Hp)/psi(z), "C.K", C.K)
# determinant only
fd = lambda q: p.single_det(C, q.reshape(7,3))[1]
print("det lap", jnp.trace(jax.hessian(fd)(z)), "det grad2", (jax.grad(fd)(z)**2).sum(), "val", fd(z))
print("expected lap ln det", -sum( (C.k*np.linalg.norm(k))**2 for k in [[1,0,0]]*3 ))
