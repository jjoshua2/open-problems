"""Checkpointed Metropolis + capped SR for the polarized bcc 27e state.
usage: python train.py rs out.npz rounds      env: CHAINS DRAWS SEED INIT MORE CAP RATE DAMP CRYSTAL=1 START=uniform|0.3|0.15 MAXSEC
"""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bcc27 as b, jax, jax.numpy as jnp
from jax.flatten_util import ravel_pytree

rs = float(sys.argv[1]); out = sys.argv[2]; rounds = int(sys.argv[3]); MAXSEC = float(os.environ.get("MAXSEC", 1e9))
chains = int(os.environ.get("CHAINS", 128)); draws = int(os.environ.get("DRAWS", 8))
seed0 = int(os.environ.get("SEED", 1)); damp = float(os.environ.get("DAMP", 0.01)); rate = float(os.environ.get("RATE", 0.5)); capstep = float(os.environ.get("CAP", 0.03))
crystal = os.environ.get("CRYSTAL", "0") == "1"
C = b.Cell(rs)
P0 = b.init(C, crystal)
FREE = os.environ.get("FREE", "u h p flow cusp fs f0 fv ft" + (" la" if crystal else "")).split()
MASK = ravel_pytree({k: jnp.full(np.shape(v), float(k in FREE)) for k, v in P0.items()})[0]
flat0, unravel = ravel_pytree({k: jnp.asarray(v, float) for k, v in P0.items()})
NC = 81
lp_one = lambda th, z: b.logpsi(C, unravel(th), z.reshape(b.N, 3))
loc = b.make_local(C)
def e_one(th, z):
    E, lp = loc(unravel(th), z); return E.real, lp.real
def o_one(th, z): return jax.grad(lambda t: lp_one(t, z).real)(th)
E_b = jax.jit(jax.vmap(e_one, (None, 0))); LP_b = jax.jit(jax.vmap(lambda th, z: lp_one(th, z).real, (None, 0)))
O_b = jax.jit(jax.vmap(o_one, (None, 0)))
A_rs = jnp.asarray(C.A)

def sweep(th, x, lp, key, step):
    acc_tot = 0.
    for j in range(b.N):
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.reshape(-1, b.N, 3).at[:, j].add(step * jax.random.normal(k1, (len(x), 3)))
        f = prop @ jnp.asarray(C.Ainv); prop = ((f - jnp.floor(f)) @ A_rs).reshape(-1, NC)
        l2 = LP_b(th, prop); u = jnp.log(jax.random.uniform(k2, (len(x),))) < 2 * (l2 - lp)
        x = jnp.where(u[:, None], prop, x); lp = jnp.where(u, l2, lp); acc_tot += u.mean()
    return x, lp, key, acc_tot / b.N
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
    E, _ = E_b(th, X); E = np.asarray(E); O = np.asarray(O_b(th, X)); n = len(X)
    rng = np.random.default_rng(seed); u = rng.normal(size=X.shape); u /= np.sqrt((u * u).sum(1))[:, None]
    dO = (np.asarray(O_b(th, X + h * u)) - np.asarray(O_b(th, X - h * u))) / (2 * h)
    K = C.K
    md = np.median(E); s = 1.4826 * np.median(np.abs(E - md)) + 1e-12; ec = np.clip(E, md - 10 * s, md + 10 * s)
    Oc = O - O.mean(0); f = (Oc * (ec - ec.mean())[:, None]).mean(0)
    F = Oc * (ec - ec.mean())[:, None]; Fc = F.reshape(chains, -1, F.shape[1]).mean(1)
    S = Oc.T @ Oc / n; r = (dO * dO).sum(1) / ((dO * dO).mean(0).sum() + 1e-30); keep = r < np.quantile(r, .999); dO = dO[keep]
    G = K * dO.T @ dO / len(dO)
    A = G + damp * K * S; d = np.sqrt(np.diag(A)) + 1e-12
    l, Q = np.linalg.eigh(A / d[:, None] / d); y = Q.T @ (f / d); sy = (Fc / d @ Q).std(0) / np.sqrt(chains)
    dt = -Q @ (y / np.maximum(l, 1e-7) * np.maximum(0, 1 - (sy / (y + 1e-30))**2)) / d
    return dt, E

def start_positions(key, start):
    if start == "uniform":
        return (jax.random.uniform(key, (chains, b.N, 3)) @ A_rs).reshape(chains, NC)
    frac = float(start)
    # crowded: all electrons inside a fraction 'frac' of the cell around a random centre
    k1, k2 = jax.random.split(key)
    c = jax.random.uniform(k1, (chains, 1, 3))
    f = c + frac * (jax.random.uniform(k2, (chains, b.N, 3)) - 0.5)
    return (f @ A_rs).reshape(chains, NC)

if os.path.exists(out) and os.environ.get("MORE") == "1":
    z = np.load(out, allow_pickle=True); th = z["th"]; done = int(z["rounds"]); hist = list(z["hist"]); x = jnp.asarray(z["x"]); key = jax.random.wrap_key_data(jnp.asarray(z["key"], jnp.uint32)); step = float(z["step"]); keep_hist = list(z["keep"])
    print("resume round", done, flush=True)
else:
    if os.environ.get("INIT"):
        z = np.load(os.environ["INIT"]); Pi = {k: (z[k] if k in z.files else P0[k]) for k in P0}
        th = ravel_pytree({k: jnp.asarray(Pi[k], float) for k in P0})[0]
    else:
        th = flat0
    done = 0; hist = []; keep_hist = []
    key = jax.random.key(seed0); x = start_positions(key, os.environ.get("START", "uniform")); step = 0.1 * C.L
th = jnp.asarray(th)
lp = LP_b(th, x)
t0 = time.time()
for _ in range(int(os.environ.get("BURN0", 30))): x, lp, key, a = sweep(th, x, lp, key, step)
step = tune(th, x, lp, key, step)
for it in range(done, done + rounds):
    x, lp, key, xs, acc = sample(th, x, lp, key, 3, draws, 2, step)
    X = xs.reshape(-1, NC)
    dt, E = sr_step(th, X, chains, seed=seed0 + it)
    dt = np.asarray(dt) * np.asarray(MASK)
    Oc_ = np.asarray(O_b(th, X)); Oc_ = Oc_ - Oc_.mean(0); S_ = Oc_.T @ Oc_ / len(X)
    q = max(np.sqrt(max(dt @ S_ @ dt, 0)), np.quantile(np.abs(Oc_ @ dt), .999) / 4)
    r = rate * min(1, capstep / max(q, 1e-12))
    c = E.reshape(chains, -1).mean(1)
    hist.append((float(E.mean()), float(c.std(ddof=1) / np.sqrt(chains)), float(E.std()), float(q)))
    keep_hist.append(np.asarray(th))
    th = th + r * jnp.asarray(dt)
    if acc < 0.35 or acc > 0.65: step = tune(th, x, lp, key, step); lp = LP_b(th, x)
    avg = np.mean(keep_hist[-max(1, len(keep_hist) // 2):] + [np.asarray(th)], 0)
    Pd = unravel(jnp.asarray(avg))
    np.savez(out, th=np.asarray(th), rounds=it + 1, hist=np.array(hist), x=np.asarray(x), key=np.asarray(jax.random.key_data(key)), step=step, keep=np.array(keep_hist[-40:]), rs=rs, crystal=crystal,
             avg_th=avg, **{k: np.asarray(v) for k, v in Pd.items()})
    print(f"round {it+1:3d} E {E.mean():12.2f} +- {c.std(ddof=1)/np.sqrt(chains):7.2f} sd {E.std():8.0f} step {q:.3f} acc {acc:.2f} [{time.time()-t0:.0f}s]", flush=True)
    if time.time() - t0 > MAXSEC:
        print("time limit reached, checkpoint saved", flush=True); break
