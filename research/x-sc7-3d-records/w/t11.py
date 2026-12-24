import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
C = p.Cell(10.); P = p.init()
print("L", C.L)
lf = lambda z: p.logpsi(C, P, z.reshape(7, 3)).real
rng = np.random.default_rng(3)
z = jnp.asarray(rng.random(21) * C.L)
g = jax.jit(jax.grad(lf))
for i in range(600): z = z + 0.002 * g(z)
y = np.asarray(z).reshape(7, 3)
print(np.round(y, 3))
# pair distances
d = y[:, None] - y[None]; d -= C.L*np.round(d/C.L); r = np.sqrt((d**2).sum(-1))
print(np.round(r, 2))
U = float(p.logU(C, P, jnp.asarray(y))); s, l = p.single_det(C, p.backflow(C, P, jnp.asarray(y)))
print("U", U, "logdet", float(l))
# compare random
for k in range(3):
    yy = rng.random((7, 3)) * C.L
    U = float(p.logU(C, P, jnp.asarray(yy))); s, l = p.single_det(C, p.backflow(C, P, jnp.asarray(yy)))
    print("rand U", U, "logdet", float(l))
# jastrow pair value vs distance along x
for rr in np.linspace(0, C.L/2, 8):
    dd = jnp.array([rr, 0., 0.]); tau = float(p.tau_of(C, dd)); R = np.sqrt(2*tau)
    print(round(rr,3), "R", round(R,3), "u", round(C.cusp * R * np.exp(-R*R), 3))
