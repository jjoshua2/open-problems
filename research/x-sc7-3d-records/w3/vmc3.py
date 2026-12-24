"""Independent checkpointed VMC for pol7b states.
python vmc3.py ckpt.npz rs out.json [start]   env: CHAINS, BURN, DRAWS, THIN, SEED, KCI, CUSP, BCUSP
start: uniform | crowd:0.3 | crowd:0.15 | walkers
"""
import os, sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pol7b as p, jax, jax.numpy as jnp
rs = float(sys.argv[2]); ck = sys.argv[1]; outj = sys.argv[3]; start = sys.argv[4] if len(sys.argv) > 4 else "uniform"
chains = int(os.environ.get("CHAINS", 256)); burn = int(os.environ.get("BURN", 60)); draws = int(os.environ.get("DRAWS", 60)); thin = int(os.environ.get("THIN", 4)); seed = int(os.environ.get("SEED", 11))
C = p.Cell(rs)
z = np.load(ck) if ck != "init" else None
Kci = int(z["Kci"]) if z is not None and "Kci" in z.files else 0
ci = None
if Kci:
    ci = p.make_ci(z["Kwaves"], z["D"])
    if os.environ.get("KTOP"):
        Kci = int(os.environ["KTOP"]); ci = p.make_ci(z["Kwaves"], z["D"][:Kci])
P0 = p.init(np.ones(len(z["D"])) if Kci else None)
if Kci and os.environ.get("KTOP"): P0["c"] = np.asarray(z["c"])[:int(os.environ["KTOP"])]
elif Kci and os.environ.get("CIFIX"):
    z0 = np.load(os.environ["CIFIX"]); o = np.argsort(-np.abs(z0["c"]))[:Kci]; P0["c"] = z0["c"][o] / np.linalg.norm(z0["c"][o])
P = {k: (np.asarray(z[k]) if z is not None and k in z.files else v) for k, v in P0.items()}
if z is not None and "avg" in z.files and os.environ.get("USE_TH") == "1":
    from jax.flatten_util import ravel_pytree
    P = ravel_pytree({k: jnp.asarray(v, float) for k, v in P0.items()})[1](jnp.asarray(z["th"]))
P = {k: jnp.asarray(v, float) for k, v in P.items()}
LP = jax.jit(jax.vmap(lambda z: p.logpsi(C, P, z.reshape(p.N, 3), ci).real, 0))
loc1 = jax.jit(jax.vmap(lambda z: p.make_local(C, ci)(P, z)[0], 0))
CH = int(os.environ.get("CHUNK", 256))
def loc(x):
    return np.concatenate([np.asarray(loc1(x[i:i + CH])) for i in range(0, len(x), CH)])
def sweep(x, lp, key, step):
    acc = 0.
    for j in range(p.N):
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.reshape(-1, p.N, 3).at[:, j].add(step * jax.random.normal(k1, (len(x), 3)))
        prop = jnp.mod(prop, C.L).reshape(-1, 21)
        l2 = LP(prop); u = jnp.log(jax.random.uniform(k2, (len(x),))) < 2 * (l2 - lp)
        x = jnp.where(u[:, None], prop, x); lp = jnp.where(u, l2, lp); acc = acc + u.mean()
    return x, lp, key, acc / p.N
sweep = jax.jit(sweep)
rng = np.random.default_rng(seed)
if start.startswith("crowd"):
    s = float(start.split(":")[1]); c = rng.random((chains, 1, 3)) * C.L
    x = (c + s * C.L * (rng.random((chains, p.N, 3)) - .5)) % C.L
elif start == "walkers" and z is not None and "x" in z.files: x = z["x"][:chains]
else: x = rng.random((chains, p.N, 3)) * C.L
x = jnp.asarray(x.reshape(chains, 21)); key = jax.random.key(seed); lp = LP(x); step = 0.1 * C.L
t0 = time.time()
for it in range(12):
    accs = []
    for _ in range(6): x, lp, key, a = sweep(x, lp, key, step); accs.append(float(a))
    a = np.mean(accs)
    if a > 0.6: step *= 1.25
    elif a < 0.4: step /= 1.25
for _ in range(burn): x, lp, key, a = sweep(x, lp, key, step)
Es = []; accs = []; lps = []
for d in range(draws):
    for _ in range(thin): x, lp, key, a = sweep(x, lp, key, step); accs.append(float(a))
    Es.append(np.asarray(loc(x))); lps.append(np.asarray(lp))
E = np.stack(Es, 1)  # chains x draws
def rhat(e):
    e = np.asarray(e); n, m = e.shape; h = m // 2
    s = np.concatenate([e[:, :h], e[:, h:2 * h]], 0); n2, m2 = s.shape
    cm = s.mean(1); W = s.var(1, ddof=1).mean(); B = m2 * cm.var(ddof=1)
    return float(np.sqrt(((m2 - 1) / m2 * W + B / m2) / W))
Er = E.real; cm = Er.mean(1)
res = dict(ck=os.path.basename(ck), rs=rs, start=start, seed=seed, samples=int(Er.size), energy=[float(Er.mean()), float(cm.std(ddof=1) / np.sqrt(chains))],
           sd=float(Er.std()), imag_max=float(np.abs(E.imag).max()), rhat=[rhat(Er), rhat(np.stack(lps, 1))], acceptance=float(np.mean(accs)),
           halves=[float(Er[:, :draws // 2].mean()), float(Er[:, draws // 2:].mean())], chain_means_sorted=[float(v) for v in np.sort(cm)[:5]],
           secs=time.time() - t0, params={k: np.asarray(v).tolist() for k, v in P.items() if k != "c"})
print(json.dumps(res), flush=True)
json.dump(res, open(outj, "w"), indent=1)
np.save(outj.replace(".json", "_x.npy"), np.asarray(x))
