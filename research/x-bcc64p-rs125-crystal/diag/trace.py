"""Trace MH chains: energy, logpsi, displacement along sweeps. usage: trace.py rs params start_sigma seed [mala]"""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crys64 as c, jax, jax.numpy as jnp
rs = float(sys.argv[1]); pf = sys.argv[2]; sig = float(sys.argv[3]); seed = int(sys.argv[4])
mala = len(sys.argv) > 5 and sys.argv[5] == "mala"
chains = int(os.environ.get("CHAINS", 8)); nsw = int(os.environ.get("NSW", 150)); every = int(os.environ.get("EVERY", 10))
C = c.Cell(rs); NCb = c.NC
z = np.load(pf); th = c.flatten({k: z[k] for k in c.KEYS}) if all(k in z.files for k in c.KEYS) else z["th"]
P = c.unflatten(jnp.asarray(th))
LP = jax.jit(jax.vmap(lambda x: c.logpsi_one(C, P, x)[0]))
GR = jax.jit(jax.vmap(jax.grad(lambda x: c.logpsi_one(C, P, x)[0])))
loc = c.make_local(C)
E_b = jax.jit(jax.vmap(lambda x: loc(P, x)[0]))
A = jnp.asarray(C.A); Ainv = jnp.asarray(C.Ainv)
def wrap(p):
    f = p @ Ainv; return ((f - jnp.floor(f)) @ A).reshape(-1, NCb)
def sweep(x, lp, key, step):
    def body(j, carry):
        x, lp, key, acc = carry
        key, k1, k2 = jax.random.split(key, 3)
        xr = x.reshape(-1, c.N, 3)
        if mala:
            g = GR(x).reshape(-1, c.N, 3)[:, j]
            drift = step ** 2 * g   # grad log|psi|^2 = 2 grad log|psi|; drift = (s^2/2) * grad log pi
            prop = wrap(xr.at[:, j].add(drift + step * jax.random.normal(k1, (len(x), 3))))
            l2 = LP(prop)
            g2 = GR(prop).reshape(-1, c.N, 3)[:, j]
            pr = prop.reshape(-1, c.N, 3)
            dd = pr[:, j] - xr[:, j]; f = dd @ Ainv; dd = dd - jnp.round(f) @ A
            # log q(x|y) - log q(y|x)
            lq = -((dd + step ** 2 * g) ** 2).sum(-1) / (2 * step ** 2) + ((-dd + step ** 2 * g2) ** 2).sum(-1) / (2 * step ** 2)
            logr = 2 * (l2 - lp) + lq
        else:
            prop = wrap(xr.at[:, j].add(step * jax.random.normal(k1, (len(x), 3))))
            l2 = LP(prop); logr = 2 * (l2 - lp)
        u = jnp.log(jax.random.uniform(k2, (len(x),))) < logr
        x = jnp.where(u[:, None], prop, x); lp = jnp.where(u, l2, lp)
        return x, lp, key, acc + u.mean()
    x, lp, key, acc = jax.lax.fori_loop(0, c.N, body, (x, lp, key, 0.))
    return x, lp, key, acc / c.N
sweep = jax.jit(sweep, static_argnums=())
def disp(X):
    from scipy.optimize import linear_sum_assignment
    out = []
    for x in np.asarray(X).reshape(-1, 64, 3):
        D = x[:, None, :] - C.sites[None]; f = D @ C.Ainv; D = D - np.round(f) @ C.A; cost = (D ** 2).sum(-1)
        ri, ci = linear_sum_assignment(cost); out.append(np.sqrt(cost[ri, ci]).mean())
    return np.array(out)
key = jax.random.key(seed)
x = C.sites[None] + sig * C.rs * np.asarray(jax.random.normal(key, (chains, c.N, 3)))
x = jnp.asarray(np.asarray(x).reshape(chains, NCb)); lp = LP(x); step = float(os.environ.get("STEP", 0.1)) * C.rs
t0 = time.time(); accs = []
print("sw E_mean E_med lp_mean disp_mean acc step", flush=True)
E0 = np.asarray(E_b(x)) * 1e6 / 64
print(0, round(E0.mean(), 1), round(np.median(E0), 1), round(float(lp.mean()), 2), round(disp(x).mean(), 1), flush=True)
for it in range(1, nsw + 1):
    x, lp, key, a = sweep(x, lp, key, step); accs.append(float(a))
    if it < 40 and it % 8 == 0 and os.environ.get("ADAPT", "1") == "1":
        aa = np.mean(accs[-8:]); step *= 1.3 if aa > 0.6 else (1 / 1.3 if aa < 0.4 else 1)
    if it % every == 0:
        E = np.asarray(E_b(x)) * 1e6 / 64
        lpr = np.asarray(LP(x))
        print(it, round(E.mean(), 1), round(np.median(E), 1), round(float(lp.mean()), 2), round(disp(x).mean(), 1), round(np.mean(accs[-every:]), 2), round(step / C.rs, 4), "lpdrift", round(float(np.abs(lpr - np.asarray(lp)).max()), 9), "per-chain E", np.round(E, 0).tolist(), "[%.0fs]" % (time.time() - t0), flush=True)
