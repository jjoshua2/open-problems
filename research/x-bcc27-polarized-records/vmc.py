"""Independent VMC evaluation with split R-hat. usage: python vmc.py rs ckpt.npz [start] env CHAINS DRAWS BURN SEED"""
import os, sys, time, numpy as np, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bcc27 as b, jax, jax.numpy as jnp
rs = float(sys.argv[1]); ck = sys.argv[2]; start = sys.argv[3] if len(sys.argv) > 3 else "uniform"
chains = int(os.environ.get("CHAINS", 64)); draws = int(os.environ.get("DRAWS", 20)); burn = int(os.environ.get("BURN", 60)); seed = int(os.environ.get("SEED", 7))
crystal = os.environ.get("CRYSTAL", "0") == "1"
C = b.Cell(rs); P0 = b.init(C, crystal)
z = np.load(ck); P = {k: jnp.asarray(z[k] if k in z.files else P0[k], float) for k in P0}
if os.environ.get("USE_TH") == "1":
    from jax.flatten_util import ravel_pytree
    P = ravel_pytree({k: jnp.asarray(v, float) for k, v in P0.items()})[1](jnp.asarray(z["th"]))
loc = jax.jit(b.make_local(C)); LP = jax.jit(jax.vmap(lambda x: b.logpsi(C, P, x.reshape(b.N, 3)).real))
E_b = jax.jit(jax.vmap(lambda x: loc(P, x)[0].real))
A = jnp.asarray(C.A); NC = 81
def sweep(x, lp, key, step):
    acc = 0.
    for j in range(b.N):
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.reshape(-1, b.N, 3).at[:, j].add(step * jax.random.normal(k1, (len(x), 3)))
        f = prop @ jnp.asarray(C.Ainv); prop = ((f - jnp.floor(f)) @ A).reshape(-1, NC)
        l2 = LP(prop); u = jnp.log(jax.random.uniform(k2, (len(x),))) < 2 * (l2 - lp)
        x = jnp.where(u[:, None], prop, x); lp = jnp.where(u, l2, lp); acc += u.mean()
    return x, lp, key, acc / b.N
sweep = jax.jit(sweep)
def rhat(Ec):  # Ec (chains, draws): split R-hat over chains, halves of draws
    ch, dr = Ec.shape; h = dr // 2
    s = np.concatenate([Ec[:, :h], Ec[:, h:2 * h]], 0)
    m = s.mean(1); W = s.var(1, ddof=1).mean(); B = h * m.var(ddof=1)
    return float(np.sqrt(((h - 1) / h * W + B / h) / W))
key = jax.random.key(seed)
if start == "uniform":
    x = (jax.random.uniform(key, (chains, b.N, 3)) @ A).reshape(chains, NC)
else:
    frac = float(start); k1, k2 = jax.random.split(key)
    f = jax.random.uniform(k1, (chains, 1, 3)) + frac * (jax.random.uniform(k2, (chains, b.N, 3)) - 0.5)
    x = (f @ A).reshape(chains, NC)
lp = LP(x); step = 0.1 * C.L
t0 = time.time()
accs = []
for it in range(burn):
    x, lp, key, a = sweep(x, lp, key, step); accs.append(float(a))
    if it < 40 and it % 8 == 7:
        aa = np.mean(accs[-8:]); step *= 1.3 if aa > 0.6 else (1 / 1.3 if aa < 0.4 else 1)
Es = []; LPs = []
for d in range(draws):
    for _ in range(3): x, lp, key, a = sweep(x, lp, key, step); accs.append(float(a))
    Es.append(np.asarray(E_b(x))); LPs.append(np.asarray(lp))
E = np.stack(Es, 1); LP_ = np.stack(LPs, 1)
cm = E.mean(1)
# block SE: chain means
se = cm.std(ddof=1) / np.sqrt(chains)
res = dict(rs=rs, ck=ck, start=start, E=float(E.mean()), se_chain=float(se), sd=float(E.std()), rhat_E=rhat(E), rhat_lp=rhat(LP_),
           acc=float(np.mean(accs)), halves=[float(E[:, :draws // 2].mean()), float(E[:, draws // 2:].mean())],
           low_chain_means=[float(v) for v in np.sort(cm)[:4]], max_chain_mean=float(cm.max()), secs=time.time() - t0,
           lp_min=float(LP_.min()), lp_max=float(LP_.max()))
print(json.dumps(res), flush=True)
