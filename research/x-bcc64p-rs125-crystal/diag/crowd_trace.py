"""Thermalize MH chains from crowded / compressed / uniform starts. usage: crowd_trace.py params start seed
start: crowd0.3 | crowd0.15 | compressed | uniform | sites"""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crys64 as c, jax, jax.numpy as jnp
pf = sys.argv[1]; start = sys.argv[2]; seed = int(sys.argv[3])
chains = int(os.environ.get("CHAINS", 8)); nsw = int(os.environ.get("NSW", 400)); every = int(os.environ.get("EVERY", 10))
C = c.Cell(125.0); NCb = c.NC; A = C.A; Ai = C.Ainv
z = np.load(pf); th = c.flatten({k: z[k] for k in c.KEYS}) if all(k in z.files for k in c.KEYS) else z["th"]
P = c.unflatten(jnp.asarray(th))
LP = jax.jit(jax.vmap(lambda x: c.logpsi_one(C, P, x)[0]))
loc = c.make_local(C)
E_b = jax.jit(jax.vmap(lambda x: loc(P, x)[0]))
A_ = jnp.asarray(A); Ainv = jnp.asarray(Ai)
def sweep(x, lp, key, step):
    def body(j, carry):
        x, lp, key, acc = carry
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.reshape(-1, c.N, 3).at[:, j].add(step * jax.random.normal(k1, (len(x), 3)))
        f = prop @ Ainv; prop = ((f - jnp.floor(f)) @ A_).reshape(-1, NCb)
        l2 = LP(prop); u = jnp.log(jax.random.uniform(k2, (len(x),))) < 2 * (l2 - lp)
        x = jnp.where(u[:, None], prop, x); lp = jnp.where(u, l2, lp)
        return x, lp, key, acc + u.mean()
    x, lp, key, acc = jax.lax.fori_loop(0, c.N, body, (x, lp, key, 0.))
    return x, lp, key, acc / c.N
sweep = jax.jit(sweep)
def rmin(X):
    out = []
    for x in np.asarray(X).reshape(-1, 64, 3):
        D = x[:,None]-x[None]; fr = D@Ai; D = D-np.round(fr)@A; d = np.sqrt((D**2).sum(-1)); np.fill_diagonal(d, 1e9); out.append(d.min())
    return np.array(out)
key = jax.random.key(seed)
if os.environ.get("FROM"):
    x = jnp.asarray(np.load(os.environ["FROM"])["x"]); step = float(os.environ.get("STEP", 0.02)) * C.rs
elif start.startswith("crowd"):
    frac = float(start[5:]); k1, k2 = jax.random.split(key)
    x = (jax.random.uniform(k1, (chains,1,3)) + frac*(jax.random.uniform(k2, (chains,c.N,3))-0.5)) @ A_
elif start == "uniform":
    x = jax.random.uniform(key, (chains,c.N,3)) @ A_
elif start == "compressed":
    x = C.sites[None] + 0.10*C.rs*jax.random.normal(key, (chains,c.N,3))
else:
    x = C.sites[None] + 0.25*C.rs*jax.random.normal(key, (chains,c.N,3))
x = jnp.asarray(np.asarray(x).reshape(chains, NCb)); lp = LP(x)
if not os.environ.get("FROM"): step = float(os.environ.get("STEP", 0.02)) * C.rs
t0 = time.time()
def report(it, acc):
    E = np.concatenate([np.asarray(E_b(x[i:i+4])) for i in range(0, chains, 4)]) * 1e6 / 64
    print(it, "E mean %.1f med %.1f" % (E.mean(), np.median(E)), "lp %.1f" % float(lp.mean()), "rmin min %.1f" % rmin(x).min(), "acc %.2f" % acc, "step/rs %.4f" % (step/C.rs), "per-chain", np.round(E,0).tolist(), "[%.0fs]" % (time.time()-t0), flush=True)
report(0, 0)
accs = []
for it in range(1, nsw+1):
    x, lp, key, a = sweep(x, lp, key, step); accs.append(float(a))
    if it % 5 == 0 and it <= 150:
        aa = np.mean(accs[-5:])
        if aa < 0.3: step /= 1.3
        elif aa > 0.7: step *= 1.3
    if it % every == 0: report(it, np.mean(accs[-every:]))
np.savez(f"crowd_{start}_{seed}.npz", x=np.asarray(x))
