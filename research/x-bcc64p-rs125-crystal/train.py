"""Damped, parameter-normalized SR for the polarized bcc64 crystal. usage: python train.py out.npz rounds
env: INIT CAP DAMP RATE REEQ CHAINS DRAWS SEED START MAXSEC MORE"""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crys64 as c, jax, jax.numpy as jnp
out = sys.argv[1]; rounds = int(sys.argv[2]); MAXSEC = float(os.environ.get("MAXSEC", 1e9))
chains = int(os.environ.get("CHAINS", 32)); draws = int(os.environ.get("DRAWS", 6))
seed0 = int(os.environ.get("SEED", 21)); damp = float(os.environ.get("DAMP", 0.05)); rate = float(os.environ.get("RATE", 1.0))
capstep = float(os.environ.get("CAP", 0.01)); CH = int(os.environ.get("CH", 6)); reeq = int(os.environ.get("REEQ", 16))
C = c.Cell(125.0); NCb = c.NC
loc = c.make_local(C)
def e_one(th, z):
    return loc(c.unflatten(th), z)[0]
E_b = jax.jit(jax.vmap(e_one, (None, 0)))
lp_one = lambda th, z: c.logpsi_one(C, c.unflatten(th), z)[0]
LP_b = jax.jit(jax.vmap(lp_one, (None, 0)))
O_b = jax.jit(jax.vmap(lambda th, z: jax.grad(lp_one)(th, z), (None, 0)))
A_ = jnp.asarray(C.A); Ainv = jnp.asarray(C.Ainv)
def sweep(th, x, lp, key, step):
    def body(j, carry):
        x, lp, key, acc = carry
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.reshape(-1, c.N, 3).at[:, j].add(step * jax.random.normal(k1, (len(x), 3)))
        f = prop @ Ainv; prop = ((f - jnp.floor(f)) @ A_).reshape(-1, NCb)
        l2 = LP_b(th, prop); u = jnp.log(jax.random.uniform(k2, (len(x),))) < 2 * (l2 - lp)
        x = jnp.where(u[:, None], prop, x); lp = jnp.where(u, l2, lp)
        return x, lp, key, acc + u.mean()
    x, lp, key, acc = jax.lax.fori_loop(0, c.N, body, (x, lp, key, 0.))
    return x, lp, key, acc / c.N
sweep = jax.jit(sweep)
def sample(th, x, lp, key, burn, draws, thin, step):
    accs = []
    for _ in range(burn): x, lp, key, a = sweep(th, x, lp, key, step); accs.append(a)
    xs = []
    for d in range(draws):
        for _ in range(thin): x, lp, key, a = sweep(th, x, lp, key, step); accs.append(a)
        xs.append(x)
    return x, lp, key, jnp.stack(xs, 1), float(np.mean([float(a) for a in accs]))
def tune(th, x, lp, key, step):
    for _ in range(6):
        xx, ll, kk = x, lp, key; accs = []
        for _ in range(6): xx, ll, kk, a = sweep(th, xx, ll, kk, step); accs.append(float(a))
        a = np.mean(accs)
        if a > 0.6: step *= 1.3
        elif a < 0.4: step /= 1.3
        else: break
    return step
def sr_step(th, X, chains, h=1e-3, seed=0):
    E = np.concatenate([np.asarray(E_b(th, X[i:i+CH])) for i in range(0, len(X), CH)]); O = np.concatenate([np.asarray(O_b(th, X[i:i+CH])) for i in range(0, len(X), CH)]); n = len(X)
    rng = np.random.default_rng(seed); u = rng.normal(size=X.shape); u /= np.sqrt((u * u).sum(1))[:, None]
    dO = np.concatenate([(np.asarray(O_b(th, X[i:i+CH] + h * u[i:i+CH])) - np.asarray(O_b(th, X[i:i+CH] - h * u[i:i+CH]))) / (2 * h) for i in range(0, len(X), CH)])
    K = 1.0
    md = np.median(E); s = 1.4826 * np.median(np.abs(E - md)) + 1e-12; ec = np.clip(E, md - 10 * s, md + 10 * s)
    Oc = O - O.mean(0); f = (Oc * (ec - ec.mean())[:, None]).mean(0)
    F = Oc * (ec - ec.mean())[:, None]; Fc = F.reshape(chains, -1, F.shape[1]).mean(1)
    S = Oc.T @ Oc / n; r = (dO * dO).sum(1) / ((dO * dO).mean(0).sum() + 1e-30); keep = r < np.quantile(r, .999); dO = dO[keep]
    G = K * dO.T @ dO / len(dO)
    A = G + damp * K * S; d = np.sqrt(np.diag(A)) + 1e-12
    l, Q = np.linalg.eigh(A / d[:, None] / d); y = Q.T @ (f / d); sy = (Fc / d @ Q).std(0) / np.sqrt(chains)
    dt = -Q @ (y / np.maximum(l, 1e-7) * np.maximum(0, 1 - (sy / (y + 1e-30))**2)) / d
    return dt, E, S
def save(th, done, hist, x, key, step, its):
    np.savez(out, th=np.asarray(th), rounds=done, hist=np.array(hist), x=np.asarray(x), key=np.asarray(jax.random.key_data(key)), step=step,
             iterates=np.array(its), **{k: np.asarray(v) for k, v in c.unflatten(th).items()})
    os.makedirs("ckpt/iters", exist_ok=True)
    base = os.path.splitext(os.path.basename(out))[0]
    for i, t in enumerate(its):
        np.savez(f"ckpt/iters/{base}_it{i:02d}.npz", th=np.asarray(t), **{k: np.asarray(v) for k, v in c.unflatten(t).items()})
if os.path.exists(out) and os.environ.get("MORE") == "1":
    z = np.load(out); th = z["th"]; done = int(z["rounds"]); hist = list(z["hist"]); its = list(z["iterates"])
    x = jnp.asarray(z["x"]); key = jax.random.wrap_key_data(jnp.asarray(z["key"], jnp.uint32)); step = float(z["step"]); print("resume round", done, flush=True)
else:
    z = np.load(os.environ["INIT"]); th = c.flatten({k: z[k] for k in c.KEYS}) if all(k in z.files for k in c.KEYS) else z["th"]
    done = 0; hist = []; its = []
    key = jax.random.key(seed0); x = jnp.asarray((C.sites[None] + 0.25 * C.rs * np.asarray(jax.random.normal(key, (chains, c.N, 3)))).reshape(chains, NCb)); step = 0.1 * C.rs
th = jnp.asarray(th)
lp = LP_b(th, x)
t0 = time.time()
if done == 0:
    for _ in range(int(os.environ.get("BURN0", 30))): x, lp, key, a = sweep(th, x, lp, key, step)
    step = tune(th, x, lp, key, step)
for it in range(done, done + rounds):
    x, lp, key, xs, acc = sample(th, x, lp, key, 2, draws, 2, step)
    X = xs.reshape(-1, NCb)
    dt, E, S = sr_step(th, X, chains, seed=seed0 + it)
    Oc_ = np.asarray(O_b(th, X)); Oc_ = Oc_ - Oc_.mean(0)
    q = max(np.sqrt(max(dt @ S @ dt, 0)), np.quantile(np.abs(Oc_ @ dt), .999) / 4)
    r = rate * min(1, capstep / max(q, 1e-12))
    sd = np.sqrt(np.maximum(np.diag(S), 0)); pn = float(np.max(np.abs(dt) * sd))
    cmean = E.reshape(chains, -1).mean(1)
    hist.append((float(E.mean()) * 1e6 / c.N, float(cmean.std(ddof=1) / np.sqrt(chains)) * 1e6 / c.N, float(E.std()) * 1e6 / c.N, float(q), float(r), pn))
    its.append(np.asarray(th))
    th = th + r * jnp.asarray(dt)
    lp = LP_b(th, x)
    for _ in range(reeq): x, lp, key, a = sweep(th, x, lp, key, step)
    if acc < 0.35 or acc > 0.65: step = tune(th, x, lp, key, step); lp = LP_b(th, x)
    save(th, it + 1, hist, x, key, step, its)
    h = hist[-1]
    print(f"round {it+1:3d} E {h[0]:10.2f} +- {h[1]:6.2f} sd {h[2]:6.1f} q {q:.4f} r {r:.2e} pnorm {pn:.4f} acc {acc:.2f} [{time.time()-t0:.0f}s]", flush=True)
    if time.time() - t0 > MAXSEC:
        print("time limit reached, checkpoint saved", flush=True); break
