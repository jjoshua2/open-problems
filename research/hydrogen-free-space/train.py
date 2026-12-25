"""Variational Monte Carlo with stochastic reconfiguration (sample-space solve with momentum, SPRING) for several
geometries of the same N at once. One parameter set is trained on all of them."""
import argparse, os, pickle, time
import jax, jax.numpy as jnp, numpy as np, scipy.linalg as sl
import jax.flatten_util
import swap, wf, lap

ap = argparse.ArgumentParser()
A = ap.add_argument
A("--n", type=int, default=10); A("--R", default="1,1.2,1.4,1.6,1.8,2,2.4,2.8,3.2,3.6"); A("--sheet", action="store_true")
A("--walkers", type=int, default=200); A("--iters", type=int, default=1000); A("--moves", type=int, default=20)
A("--burn", type=int, default=600); A("--lr", type=float, default=.1); A("--t0", type=float, default=500.)
A("--damp", type=float, default=1e-3); A("--mu", type=float, default=.95); A("--maxnorm", type=float, default=.15)
A("--init"); A("--out", required=True); A("--seed", type=int, default=0); A("--hours", type=float, default=100.)
A("--outer", action="store_true"); A("--leaf", action="store_true", help="scale the step of every array of weights by its own sensitivity; --damp is then relative to the mean row"); A("--chunk", type=int, default=0); A("--start-iter", type=int, default=0)
a = ap.parse_args()
Rs = np.array([float(r) for r in a.R.split(",")]); n = a.n; ng, W = len(Rs), a.walkers
ft = jnp.float32; a_outer = a.outer
geo = jnp.asarray(np.stack([wf.sheet(int(round(n**.5)), r) if a.sheet else wf.chain(n, r) for r in Rs]), ft)
rng = np.random.default_rng(a.seed); key = jax.random.PRNGKey(a.seed)
if a.sheet:
    L = int(round(n**.5)); sub = np.array([(i+j) % 2 for i in range(L) for j in range(L)])
else: sub = np.arange(n) % 2
order = np.r_[np.flatnonzero(sub == 0), np.flatnonzero(sub == 1)]


def start(rng):
    x = np.asarray(geo)[:, None, order]+.5*rng.normal(size=(ng, W, n, 3))
    fl = rng.random((ng, W)) < .5                                           # both spin patterns
    y = np.concatenate([x[:, :, n//2:], x[:, :, :n//2]], 2)
    return jnp.asarray(np.where(fl[..., None, None], y, x).reshape(ng, W, 3*n), ft)


mom = None; step = np.full(ng, .2); x = None
if a.init:
    st = pickle.load(open(a.init, "rb")); p = jax.tree.map(lambda v: jnp.asarray(v, ft), st["p"])
    if st.get("x") is not None and st["x"].shape == (ng, W, 3*n) and np.allclose(st["R"], Rs):
        x = jnp.asarray(st["x"], ft); step = st["step"]; mom = st["mom"]
else: p = jax.tree.map(lambda v: jnp.asarray(v, ft), wf.init(a.seed))
flat0, unravel = jax.flatten_util.ravel_pytree(p); P = flat0.size
warm = x is not None
if x is None: x = start(rng)
chunk = a.chunk or (max(1, 128//W) if n <= 10 else 1)


def lpg(p, x):
    f = lambda R, y: jax.vmap(lambda z: wf.logpsi(p, g, z)[1])(y) if (g := wf.geometry(p, R)) is not None else None
    return jax.vmap(f)(geo, x)


@jax.jit
def sample(p, x, key, step, nm):
    """nm Gaussian moves, every second one followed by an up-down exchange."""
    r0 = jnp.sqrt(jnp.sum((geo[:, 1]-geo[:, 0])**2, -1)); gg = jax.vmap(lambda R: wf.geometry(p, R))(geo)
    f = lambda g, y: jax.vmap(lambda z: wf.logpsi(p, g, z)[1])(y)
    mv = lambda sw: jax.vmap(lambda g, r, y, l, k, h: swap.step(lambda z: f(g, z), n, r, y, l, k, h, sw))
    def body(i, s):
        x, lp, key, acc = s
        key, k1, k2, k3 = jax.random.split(key, 4)
        x, lp, a = mv(False)(gg, r0, x, lp, jax.random.split(k1, ng), step)
        x, lp = jax.lax.cond(i % 2 == 0, lambda z: mv(True)(gg, r0, *z, jax.random.split(k2, ng), step)[:2], lambda z: z, (x, lp))
        if a_outer: x, lp = jax.vmap(lambda g, y, l, k: swap.outer(lambda z: f(g, z), n, y, l, k)[:2])(gg, x, lp, jax.random.split(k3, ng))
        return x, lp, key, acc+a
    x, lp, key, acc = jax.lax.fori_loop(0, nm, body, (x, lpg(p, x), key, jnp.zeros(ng, x.dtype)))
    return x, key, acc/nm


@jax.jit
def eloc(p, x):
    def one(z):
        R, y = z
        _, g, l = lap.value_grad_lap(p, wf.geometry(p, R), y)
        return -.5*(l+jnp.sum(g*g, -1))+jax.vmap(lambda q: wf.potential(q, R))(y)
    return jax.lax.map(one, (geo, x))


@jax.jit
def ograd(p, x):
    def f(fl, R, z):
        q = unravel(fl); return wf.logpsi(q, wf.geometry(q, R), z)[1]
    fl = jax.flatten_util.ravel_pytree(p)[0]
    O = jax.vmap(jax.vmap(jax.grad(f), (None, None, 0)), (None, 0, 0))(fl, geo, x)
    O = jnp.where(jnp.all(jnp.isfinite(O), -1, keepdims=True), O, 0.)
    O = (O-jnp.mean(O, 1, keepdims=True)).reshape(ng*W, -1)/np.sqrt(ng*W)
    nr = jnp.sqrt(jnp.sum(O*O, -1)); md = jnp.median(nr.reshape(ng, W), 1)[:, None]      # tame rows close to a node
    O = O*jnp.minimum(1., 4*jnp.broadcast_to(md, (ng, W)).ravel()/(nr+1e-30))[:, None]
    return O


@jax.jit
def upd(O, y, mom, mu): return O.T@y+mu*mom


fl = flat0; mom = jnp.zeros(P, ft) if mom is None else jnp.asarray(mom, ft)
if not warm or a.burn:
    for b in range(max(1, a.burn//50)):
        x, key, acc = sample(p, x, key, jnp.asarray(step, ft), 50); step *= np.exp(.6*(np.asarray(acc)-.5))
edges = np.cumsum([0]+[v.size for v in jax.tree.leaves(p)]); lv = None
log = open(a.out+".log", "a"); t0 = time.time(); hist = []; best = []
print(f"params {P} geometries {ng} walkers {W}", file=log, flush=True)
for it in range(a.start_iter, a.start_iter+a.iters):
    x, key, acc = sample(p, x, key, jnp.asarray(step, ft), a.moves); step *= np.exp(.2*(np.asarray(acc)-.5))
    e = np.asarray(eloc(p, x), np.float64)
    bad = ~np.isfinite(e)
    if bad.any():                                                           # restart lost walkers from good ones
        xn = np.array(x)
        for g_, w_ in zip(*np.nonzero(bad)): xn[g_, w_] = xn[g_, rng.choice(np.flatnonzero(~bad[g_]))]
        x = jnp.asarray(xn); print(f"{it+1:5d} {bad.sum()} walkers restarted", file=log, flush=True)
    med = np.nanmedian(np.where(bad, np.nan, e), 1, keepdims=True); e = np.where(bad, med, e); mad = np.mean(np.abs(e-med), 1, keepdims=True)
    ec = np.clip(np.nan_to_num(e, nan=med.mean()), med-5*mad, med+5*mad)
    hist.append(np.r_[ec.mean(1)/n, ec.std(1)])
    eps = (ec-ec.mean(1, keepdims=True)).ravel()/np.sqrt(ng*W)
    O = ograd(p, x)
    if a.leaf:
        q = np.maximum(np.add.reduceat(np.asarray(jnp.sum(O*O, 0), np.float64), edges[:-1])/np.diff(edges), 1e-12)
        lv = q if lv is None else .95*lv+.05*q; scale = jnp.asarray(np.repeat(np.sqrt(lv), np.diff(edges)), ft); O = O/scale
    On = np.asarray(O, np.float64); Tm = On@On.T; del On           # double precision: rows differ by 1e3 in size
    rhs = -eps-a.mu*np.asarray(O@mom, np.float64)
    if not np.isfinite(Tm).all() or not np.isfinite(rhs).all():
        print(f"{it+1:5d} skipped: non-finite gradients in rows {np.flatnonzero(~np.isfinite(Tm.diagonal()))}", file=log, flush=True); continue
    dmp = a.damp*Tm.diagonal().mean() if a.leaf else max(a.damp, 1e-9*Tm.diagonal().max())
    for _ in range(6):                                                      # single precision can cost positivity
        try: y = sl.cho_solve(sl.cho_factor(Tm+dmp*np.eye(len(Tm)), check_finite=False), rhs); break
        except np.linalg.LinAlgError: dmp *= 10; print(f"{it+1:5d} damping raised to {dmp:.1e}, largest row {Tm.diagonal().max():.1e}", file=log, flush=True)
    mom = upd(O, jnp.asarray(y, ft), mom, a.mu)
    lr = a.lr/(1+it/a.t0)
    nrm = float(np.linalg.norm(np.asarray(O@mom)))                          # change of log psi, rms
    sc = min(lr, a.maxnorm/max(nrm, 1e-12)); fl = fl+sc*(mom/scale if a.leaf else mom); p = unravel(fl)
    if (it+1) % 20 == 0 or it == a.start_iter:
        m = np.mean(hist[-20:], 0)
        print(f"{it+1:5d} {(time.time()-t0)/60:6.1f}m acc {np.mean(np.asarray(acc)):.2f} nrm {nrm:.2f} E/N "
              + " ".join(f"{v:.5f}" for v in m[:ng])+" sd "+" ".join(f"{v:.2f}" for v in m[ng:]), file=log, flush=True)
    done = time.time()-t0 > a.hours*3600 or it == a.start_iter+a.iters-1
    if (it+1) % 25 == 0 or done:
        s = dict(p=jax.tree.map(np.asarray, p), x=np.asarray(x), step=step, mom=np.asarray(mom), R=Rs, n=n, it=it+1)
        pickle.dump(s, open(a.out+".tmp", "wb")); os.replace(a.out+".tmp", a.out+".pkl")
        np.save(a.out+"_hist.npy", np.array(hist))
        if (it+1) % 100 == 0: pickle.dump(s, open(f"{a.out}_{it+1}.pkl", "wb"))
    if done: break
