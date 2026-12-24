import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
C = p.Cell(10.); P = p.init()
loc = jax.jit(p.make_local(C))
rng = np.random.default_rng(3); x = rng.random((7, 3)) * C.L
# move electron 1 toward electron 0
d = x[1] - x[0]; d -= C.L * np.round(d / C.L); u = d / np.linalg.norm(d)
for rr in [0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.003]:
    y = x.copy(); y[1] = x[0] + rr * u
    E, lp = loc(P, y.ravel()); V = p.potential(C, y)
    print(rr, "E", float(E.real), "V", float(V), "T", float(E.real - V), "lp", float(lp.real))
# cusp check: d log psi / d r along approach, for Jastrow only and full
def lj(z): return p.logpsi(C, P, z.reshape(7, 3)).real
for rr in [0.01, 0.003]:
    y = x.copy(); y[1] = x[0] + rr * u
    g = np.array(jax.grad(lj)(y.ravel())).reshape(7, 3)
    print(rr, "dlogpsi/dr electron1 along u", (g[1] - g[0]) @ u / 2, "expected 1/4 * rs =", C.rs / 4)
