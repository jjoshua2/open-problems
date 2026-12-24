import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
from jax.flatten_util import ravel_pytree
C = p.Cell(10.); P = p.init()
flat0, unravel = ravel_pytree({k: jnp.asarray(v, float) for k, v in P.items()})
LP = jax.jit(jax.vmap(lambda P, z: p.logpsi(C, P, z.reshape(7, 3)).real, (None, 0)))
loc = jax.jit(jax.vmap(p.make_local(C), (None, 0)))
def run(P, n=512, steps=250, seed=3):
    rng = np.random.default_rng(seed); x = rng.random((n, 21)) * C.L; lp = np.array(LP(P, x)); step = 0.08 * C.L
    for it in range(steps):
        for j in range(7):
            prop = x.reshape(-1, 7, 3).copy(); prop[:, j] = (prop[:, j] + step * rng.normal(size=(n, 3))) % C.L; prop = prop.reshape(-1, 21)
            l2 = np.asarray(LP(P, prop)); u = np.log(rng.random(n)) < 2 * (l2 - lp)
            x[u] = prop[u]; lp[u] = l2[u]
    E = np.asarray(loc(P, x)[0]).real
    return x, E
x, E = run(P)
print("base", E.mean(), E.std()/np.sqrt(len(E)))
# scan u[0]
for a in [-2, -1, -0.5, 0.5, 1, 2]:
    P2 = dict(P); P2["u"] = P["u"].copy(); P2["u"][0] = a
    xx, E2 = run(P2)
    print("u0", a, E2.mean(), E2.std()/np.sqrt(len(E2)))
