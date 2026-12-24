"""Independent VMC of a crystal param file (npz with the 5 keys, or 'th'), split R-hat.
usage: python vmc.py params.npz start seed   start: sites | uniform | crowd0.3 | crowd0.15 | compressed
env: CHAINS DRAWS BURN THIN TAG. Energies in uHa/e. Saves samples to vmc/<TAG>.npz"""
import os, sys, time, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crys64 as c, jax, jax.numpy as jnp
THREE = os.environ.get("THREE", "0") == "1"
if THREE:
    import crys64_3b as c3
pf = sys.argv[1]; start = sys.argv[2]; seed = int(sys.argv[3])
chains = int(os.environ.get("CHAINS", 32)); draws = int(os.environ.get("DRAWS", 24)); burn = int(os.environ.get("BURN", 60)); thin = int(os.environ.get("THIN", 3))
tag = os.environ.get("TAG", "run"); CH = int(os.environ.get("CH", 6))
C = c.Cell(125.0)
if THREE: c3.setup(C)
z = np.load(pf)
th = z["th"] if "th" in z.files else c.flatten({k: z[k] for k in c.KEYS})
P = c3.unflatten3(jnp.asarray(th)) if THREE else c.unflatten(jnp.asarray(th))
LP = jax.jit(jax.vmap(lambda x: (c3.logpsi_one3(C, P, x)[0] if THREE else c.logpsi_one(C, P, x)[0])))
loc = c3.make_local3(C) if THREE else c.make_local(C)
E_b = jax.jit(jax.vmap(lambda x: loc(P, x)[0]))
A = jnp.asarray(C.A); Ainv = jnp.asarray(C.Ainv); NCb = c.NC
def sweep(x, lp, key, step):
    def body(j, carry):
        x, lp, key, acc = carry
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.reshape(-1, c.N, 3).at[:, j].add(step * jax.random.normal(k1, (len(x), 3)))
        f = prop @ Ainv; prop = ((f - jnp.floor(f)) @ A).reshape(-1, NCb)
        l2 = LP(prop); u = jnp.log(jax.random.uniform(k2, (len(x),))) < 2 * (l2 - lp)
        x = jnp.where(u[:, None], prop, x); lp = jnp.where(u, l2, lp)
        return x, lp, key, acc + u.mean()
    x, lp, key, acc = jax.lax.fori_loop(0, c.N, body, (x, lp, key, 0.))
    return x, lp, key, acc / c.N
sweep = jax.jit(sweep)
def rhat(Ec):
    ch, dr = Ec.shape; h = dr // 2
    s = np.concatenate([Ec[:, :h], Ec[:, h:2 * h]], 0)
    m = s.mean(1); W = s.var(1, ddof=1).mean(); B = h * m.var(ddof=1)
    return float(np.sqrt(((h - 1) / h * W + B / h) / W))
key = jax.random.key(seed)
sites = C.sites
if start == "sites":
    x = sites[None] + 0.25 * C.rs * np.asarray(jax.random.normal(key, (chains, c.N, 3)))
elif start == "uniform":
    x = np.asarray(jax.random.uniform(key, (chains, c.N, 3)) @ A)
elif start.startswith("crowd"):
    frac = float(start[5:]); k1, k2 = jax.random.split(key)
    f = jax.random.uniform(k1, (chains, 1, 3)) + frac * (jax.random.uniform(k2, (chains, c.N, 3)) - 0.5)
    x = np.asarray(f @ A)
elif start == "compressed":   # electrons squeezed toward crystal sites (0.5x displacements), lattice kept
    x = sites[None] + 0.10 * C.rs * np.asarray(jax.random.normal(key, (chains, c.N, 3)))
x = jnp.asarray(np.asarray(x).reshape(chains, NCb))
lp = LP(x); step = 0.1 * C.rs
t0 = time.time(); accs = []
for it in range(burn):
    x, lp, key, a = sweep(x, lp, key, step); accs.append(float(a))
    if it < 40 and it % 8 == 7:
        aa = np.mean(accs[-8:]); step *= 1.3 if aa > 0.6 else (1 / 1.3 if aa < 0.4 else 1)
Es = []; LPs = []
for d in range(draws):
    for _ in range(thin): x, lp, key, a = sweep(x, lp, key, step); accs.append(float(a))
    Es.append(np.concatenate([np.asarray(E_b(x[i:i+CH])) for i in range(0, chains, CH)])); LPs.append(np.asarray(lp))
E = np.stack(Es, 1) * 1e6 / c.N; LP_ = np.stack(LPs, 1)
cm = E.mean(1); se = cm.std(ddof=1) / np.sqrt(chains)
# block SE over draws too
res = dict(params=pf, start=start, seed=seed, chains=chains, draws=draws, E=float(E.mean()), se_chain=float(se), sd=float(E.std()),
           rhat_E=rhat(E), rhat_lp=rhat(LP_), acc=float(np.mean(accs)), halves=[float(E[:, :draws // 2].mean()), float(E[:, draws // 2:].mean())],
           low_chain_means=[float(v) for v in np.sort(cm)[:3]], max_chain_mean=float(cm.max()), secs=time.time() - t0)
os.makedirs("vmc", exist_ok=True)
np.savez(f"vmc/{tag}.npz", E=E, LP=LP_, x=np.asarray(x))
print(json.dumps(res), flush=True)
