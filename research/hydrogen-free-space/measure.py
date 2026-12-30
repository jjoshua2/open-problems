"""Energy and observables of a trained state from fresh chains (all-electron Metropolis with spin exchanges, started near the protons).

Observables, from the same samples:
  E, variance of the local energy
  C(I,J) = <S_I S_J>, S_I = half the spin in atom I's cell (nearest proton), and the charge fluctuations <dN_I dN_J>
  spread2 = (<Z^2>-<Z>^2)/N, Z = sum of electron z: the localization length squared of an open chain (Resta/Souza):
            bounded in an insulator, growing with length in a metal
"""
import argparse, json, pickle, time
import jax, jax.numpy as jnp, numpy as np
import swap, wf, lap
ap = argparse.ArgumentParser(); A = ap.add_argument
A("--outer", action="store_true"); A("ckpt"); A("--n", type=int, default=10); A("--R", required=True); A("--sheet", action="store_true")
A("--chains", type=int, default=512); A("--blocks", type=int, default=64); A("--thin", type=int, default=30)
A("--burn", type=int, default=3000); A("--seed", type=int, default=11); A("--out"); A("--eb", type=int, default=128)
a = ap.parse_args(); n = a.n; ft = jnp.float32; res = {}
p = jax.tree.map(lambda v: jnp.asarray(v, ft), pickle.load(open(a.ckpt, "rb"))["p"])
W = a.chains


@jax.jit
def run(p, R, x, key, size, nm):
    """nm Gaussian moves, each followed by an up-down exchange."""
    g = wf.geometry(p, R); f = jax.vmap(lambda z: wf.logpsi(p, g, z)[1]); r0 = jnp.sqrt(jnp.sum((R[1]-R[0])**2))
    def body(i, s):
        x, lp, key, a1, a2 = s; key, k1, k2 = jax.random.split(key, 3)
        x, lp, u = swap.step(f, n, r0, x, lp, k1, size, False); x, lp, v = swap.step(f, n, r0, x, lp, k2, size, True)
        if a.outer: x, lp, _ = swap.outer(f, n, x, lp, jax.random.fold_in(k2, 1))
        return x, lp, key, a1+u, a2+v
    x, _, key, a1, a2 = jax.lax.fori_loop(0, nm, body, (x, f(x), key, 0., 0.)); return x, key, a1/nm, a2/nm


@jax.jit
def eloc(p, R, x):
    def one(y):
        _, g, l = lap.value_grad_lap(p, wf.geometry(p, R), y)
        t = .5*jnp.sum(g*g, -1)
        return -.5*l-t+jax.vmap(lambda q: wf.potential(q, R))(y), t
    e, t = jax.lax.map(one, x.reshape(-1, min(a.eb, W), 3*n)); return e.ravel(), t.ravel()


for Rv in [float(r) for r in a.R.split(",")]:
    t0 = time.time(); rng = np.random.default_rng(a.seed); key = jax.random.PRNGKey(a.seed)
    L = int(round(n**.5)); at = wf.sheet(L, Rv) if a.sheet else wf.chain(n, Rv); R = jnp.asarray(at, ft)
    sub = np.array([(i+j) % 2 for i in range(L) for j in range(L)]) if a.sheet else np.arange(n) % 2
    o = np.r_[np.flatnonzero(sub == 0), np.flatnonzero(sub == 1)]; o2 = np.r_[o[n//2:], o[:n//2]]
    x = np.where(rng.random(W)[:, None, None] < .5, at[o][None], at[o2][None])+.5*rng.normal(size=(W, n, 3))
    x = jnp.asarray(x.reshape(W, -1), ft); step = .2
    for b in range(a.burn//50):
        x, key, acc, sw = run(p, R, x, key, step, 50); step *= float(np.exp(.5*(acc-.5)))
    es, sz, nn, zz, tg = [], [], [], [], []
    for b in range(a.blocks):
        x, key, acc, sw = run(p, R, x, key, step, a.thin); e, t = eloc(p, R, x); es.append(np.asarray(e, float)); tg.append(np.asarray(t, float))
        r = np.asarray(x, float).reshape(W, n, 3); c = np.argmin(((r[:, :, None]-at)**2).sum(-1), -1)
        u = np.stack([np.bincount((c[:, :n//2]+n*np.arange(W)[:, None]).ravel(), minlength=W*n).reshape(W, n),
                      np.bincount((c[:, n//2:]+n*np.arange(W)[:, None]).ravel(), minlength=W*n).reshape(W, n)])
        sz.append((u[0]-u[1])/2.); nn.append(u[0]+u[1]); zz.append(r[:, :, 2].sum(1)-at[:, 2].sum())
    e = np.array(es); s = np.concatenate(sz); q = np.concatenate(nn)-1.; z = np.array(zz)
    cm = e.mean(0); d = dict(R=Rv, n=n, E=e.mean()/n, se=cm.std(ddof=1)/np.sqrt(W)/n, var=e.var()/n, samples=e.size,
        tgrad=np.mean(tg)/n, spread2=z.var()/n, spread2_se=float((z**2).mean(0).std()/np.sqrt(W)/n), dbl=float(np.mean(np.concatenate(nn) >= 2)),
        SS=(s.T@s/len(s)).tolist(), QQ=(np.cov(q.T)).tolist(), acc=float(acc), swap_acc=float(sw), stag2=float(np.mean(((s*(-1)**np.arange(n)).sum(1)*2/n)**2)), sec=time.time()-t0)
    # block errors as a check on the chain errors
    d["first_half"] = e[:len(e)//2].mean()/n; d["second_half"] = e[len(e)//2:].mean()/n
    res[Rv] = d
    print(f"N {n} R {Rv:.3f} E/N {d['E']:.6f} +- {d['se']:.6f} var/N {d['var']:.4f} halves {d['first_half']:.6f} {d['second_half']:.6f} "
          f"spread2 {d['spread2']:.4f} dbl {d['dbl']:.4f} S01 {np.mean([d['SS'][i][i+1] for i in range(n-1)]):.4f}  swaps {d['swap_acc']:.3f} {d['sec']:.0f}s", flush=True)
    if a.out: json.dump(res, open(a.out, "w"))
