import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
rs=10.; C = p.Cell(rs); P = p.init()
rng = np.random.default_rng(3)
def kin(f, z):
    g = jax.grad(f)(z); H = jax.hessian(f)(z); return float(-C.K * (jnp.trace(H) + (g*g).sum()))
def lpdet(z):
    s, l = p.single_det(C, z.reshape(7, 3)); return l
lj = lambda z: p.logU(C, P, z.reshape(7, 3))
lf = lambda z: p.logpsi(C, P, z.reshape(7, 3)).real
X = rng.random((48, 21)) * C.L
rows = []
for z in X:
    V = float(p.potential(C, z.reshape(7, 3)))
    rows.append((kin(lpdet, z), kin(lj, z), kin(lf, z), V))
rows = np.array(rows)
print("Tdet", rows[:,0].mean(), "TU", rows[:,1].mean(), "Tfull", rows[:,2].mean(), "V", rows[:,3].mean())
print("E det", (rows[:,0]+rows[:,3]).mean(), "E full", (rows[:,2]+rows[:,3]).mean())
