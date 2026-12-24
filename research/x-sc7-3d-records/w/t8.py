import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w")
import pol7 as p, jax, jax.numpy as jnp
C = p.Cell(10.); P = p.init()
loc = jax.jit(jax.vmap(p.make_local(C), (None, 0)))
LP = jax.jit(jax.vmap(lambda P, z: p.logpsi(C, P, z.reshape(7, 3)).real, (None, 0)))
rng = np.random.default_rng(3); n = 128; x = rng.random((n, 21)) * C.L
lp = np.array(LP(P, x)); step = 0.08 * C.L; acc = 0; cnt = 0
def mind(x):
    y = x.reshape(-1, 7, 3); d = y[:, :, None] - y[:, None]; d -= C.L * np.round(d / C.L); r = np.sqrt((d**2).sum(-1)) + np.eye(7) * 99
    return r.min((1, 2))
for it in range(200):
    for j in range(7):
        prop = x.reshape(-1, 7, 3).copy(); prop[:, j] = (prop[:, j] + step * rng.normal(size=(n, 3))) % C.L; prop = prop.reshape(-1, 21)
        l2 = np.asarray(LP(P, prop)); u = np.log(rng.random(n)) < 2 * (l2 - lp)
        x[u] = prop[u]; lp[u] = l2[u]; acc += u.mean(); cnt += 1
    if it % 20 == 0 or it > 195:
        E, l = loc(P, x); E = np.asarray(E).real; l = np.asarray(l).real
        m = mind(x)
        print(it, "acc", acc/cnt, "E %.0f" % E.mean(), "lp mean %.2f" % lp.mean(), "recomputed lp %.2f" % l.mean(), "min dist median %.3f" % np.median(m), "corr lp,E", np.corrcoef(lp, E)[0,1], flush=True)
        acc = 0; cnt = 0
