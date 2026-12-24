import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
C = p.Cell(10.); P = p.init()
loc = jax.jit(jax.vmap(p.make_local(C), (None, 0)))
LP = jax.jit(jax.vmap(lambda P, z: p.logpsi(C, P, z.reshape(7, 3)).real, (None, 0)))
rng = np.random.default_rng(3); n = 256; x = rng.random((n, 21)) * C.L
lp = np.array(LP(P, x)); step = 0.08 * C.L
for it in range(200):
    for j in range(7):
        prop = x.reshape(-1, 7, 3).copy(); prop[:, j] = (prop[:, j] + step * rng.normal(size=(n, 3))) % C.L; prop = prop.reshape(-1, 21)
        l2 = np.asarray(LP(P, prop)); u = np.log(rng.random(n)) < 2 * (l2 - lp)
        x[u] = prop[u]; lp[u] = l2[u]
E, l = loc(P, x); E = np.asarray(E).real; l = np.asarray(l).real
y = x.reshape(-1, 7, 3); d = y[:, :, None] - y[:, None]; d -= C.L * np.round(d / C.L); r = np.sqrt((d**2).sum(-1)) + np.eye(7) * 99
md = r.min((1, 2))
# distance to node: |det|
det = np.array([float(p.single_det(C, p.backflow(C, P, jnp.asarray(yy)))[1]) for yy in y])
o = np.argsort(E)
print("E quantiles", np.percentile(E, [1, 5, 25, 50, 75, 95, 99]))
for i in list(o[:3]) + list(o[-6:]):
    print("E %.0f lp %.2f mind %.3f det %.4f" % (E[i], l[i], md[i], det[i]))
print("corr E, log|det|", np.corrcoef(E, np.log(np.abs(det)))[0, 1])
