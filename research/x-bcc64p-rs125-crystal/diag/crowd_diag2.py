import sys; sys.path.insert(0,'.')
import numpy as np, crys64 as c, jax, jax.numpy as jnp
C = c.Cell(125.0); A = C.A; Ai = C.Ainv
z = np.load("ckpt/sr_dula.npz"); P = c.unflatten(jnp.asarray(z["th"]))
loc = jax.jit(c.make_local(C))
rng = np.random.default_rng(1)
_ = rng.normal(size=(3,64,3)); _ = rng.uniform(size=(1,3)) + 0.15*(rng.uniform(size=(64,3))-0.5)
Xs = []
for k in range(8):
    fr0 = rng.uniform(size=(1,3)) + 0.15*(rng.uniform(size=(64,3))-0.5); Xs.append((fr0 @ A).reshape(192))
for k, X in enumerate(Xs):
    E, lp = loc(P, jnp.asarray(X)); V = float(C.vfun(jnp.asarray(X)))
    x = X.reshape(64,3); D = x[:,None]-x[None]; fr = D@Ai; D = D-np.round(fr)@A; d = np.sqrt((D**2).sum(-1)); np.fill_diagonal(d, 1e9)
    close = np.argwhere(np.triu(d < 30, 1))
    # clusters: union pairs closer than 30
    par = list(range(64))
    def fd(i):
        while par[i]!=i: i=par[i]
        return i
    for i,j in close: par[fd(i)] = fd(j)
    groups = {}
    for i in range(64): groups.setdefault(fd(i), []).append(i)
    sizes = sorted([len(g) for g in groups.values()], reverse=True)
    print(k, "E %.0f V %.0f T %.0f lp %.1f" % (E*1e6/64, V*1e6/64, (E-V)*1e6/64, lp), "npairs<30:", len(close), "cluster sizes>1:", [s for s in sizes if s > 1], "rmin %.2f" % d.min())
