import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
C = p.Cell(10.); P = p.init()
loc = jax.jit(jax.vmap(p.make_local(C), (None, 0)))
LP = jax.jit(jax.vmap(lambda P, z: p.logpsi(C, P, z.reshape(7, 3)).real, (None, 0)))
rng = np.random.default_rng(3); x = rng.random((128, 21)) * C.L
lp = np.array(LP(P, x)); step = 0.08 * C.L
for it in range(150):
    for j in range(7):
        prop = x.reshape(-1, 7, 3).copy(); prop[:, j] = (prop[:, j] + step * rng.normal(size=(len(x), 3))) % C.L; prop = prop.reshape(-1, 21)
        l2 = np.asarray(LP(P, prop)); u = np.log(rng.random(len(x))) < 2 * (l2 - lp)
        x[u] = prop[u]; lp[u] = l2[u]
    if it % 25 == 0 or it > 140:
        E = np.asarray(loc(P, x)[0]).real; print(it, "E", E.mean(), "median", np.median(E), "min", E.min(), "max", E.max(), flush=True)
