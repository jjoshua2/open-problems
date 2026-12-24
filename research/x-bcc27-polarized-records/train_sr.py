"""SVD-truncated damped SR with reweighted line search, for bcc27 (smooth periodic ansatz).
usage: python train_sr.py rs out.npz rounds
env: INIT (params npz), CHAINS(16) DRAWS(8) DAMP(0.03) CAP(0.01) TRUNC(1e-3) SEED FREE CRYSTAL MAXSEC MORE TBSCALE START
Every round saves the checkpoint (th, walker positions, RNG key, step, iterates) so it can resume with MORE=1."""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bcc27 as b, jax, jax.numpy as jnp
from jax.flatten_util import ravel_pytree
rs = float(sys.argv[1]); out = sys.argv[2]; rounds = int(sys.argv[3]); MAXSEC = float(os.environ.get("MAXSEC", 1e9))
chains = int(os.environ.get("CHAINS", 16)); draws = int(os.environ.get("DRAWS", 4))
seed0 = int(os.environ.get("SEED", 21)); damp = float(os.environ.get("DAMP", 0.03)); capstep = float(os.environ.get("CAP", 0.5))
trunc = float(os.environ.get("TRUNC", 1e-5)); capsr = float(os.environ.get("CAPSR", 0.3)); reeq = int(os.environ.get("REEQ", 8))
crystal = os.environ.get("CRYSTAL", "0") == "1"
C = b.Cell(rs); P0 = b.init(C, crystal)
FREE = os.environ.get("FREE", "u h p flow cusp fs f0 fv ft" + (" la" if crystal else "")).split()
flat0, unravel = ravel_pytree({k: jnp.asarray(v, float) for k, v in P0.items()})
MASK = np.asarray(ravel_pytree({k: jnp.full(np.shape(v), float(k in FREE)) for k, v in P0.items()})[0])
NC = 81
loc = b.make_local(C)
E_b = jax.jit(jax.vmap(lambda th, z: loc(unravel(th), z)[0].real, (None, 0)))
lp_one = lambda th, z: b.logpsi(C, unravel(th), z.reshape(b.N, 3))
LP_b = jax.jit(jax.vmap(lambda th, z: lp_one(th, z).real, (None, 0)))
O_b = jax.jit(jax.vmap(lambda th, z: jax.grad(lambda t: lp_one(t, z).real)(th), (None, 0)))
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
def sr_dir(th, X):
    """Column-normalized damped SR: O_k / scale_k, S_norm, solve (S_norm + damp I) dx_norm = -f_norm on modes
    >= trunc * max eigenvalue, dx = dx_norm / scale. Returns dx and the column scales."""
    E = np.asarray(E_b(th, X)); O = np.asarray(O_b(th, X)); n = len(X)
    md = np.median(E); s = 1.4826 * np.median(np.abs(E - md)) + 1e-12; ec = np.clip(E, md - 10 * s, md + 10 * s)
    Oc = (O - O.mean(0)) * MASK
    scale = np.sqrt((Oc ** 2).mean(0) + 1e-6)
    On = Oc / scale
    f = (On * (ec - ec.mean())[:, None]).mean(0)
    S = On.T @ On / n
    w, V = np.linalg.eigh(S)
    keep = (w >= trunc * w.max()) & (w > 0)
    coef = (V[:, keep].T @ f) / (w[keep] + damp)
    dxn = -(V[:, keep] @ coef)
    dt = dxn / scale * MASK
    return dt, E, int(keep.sum()), len(w), S, scale
def wmean_se(E, lw, chains):
    lw = lw - lw.max(); w = np.exp(lw); ess = w.sum() ** 2 / (w ** 2).sum() / len(w)
    m = (w * E).sum() / w.sum()
    # chain-blocked SE of the weighted mean
    wc = w.reshape(chains, -1); Ec = E.reshape(chains, -1)
    num = (wc * (Ec - m)).sum(1); se = np.sqrt((num ** 2).sum()) * chains / (chains - 1) / w.sum() * np.sqrt((chains - 1) / chains) * np.sqrt(chains) / np.sqrt(chains)
    se = np.sqrt((num ** 2).sum() * chains / (chains - 1)) / w.sum()
    return m, ess, se
def save(th, done, hist, x, key, step, its):
    Pd = unravel(jnp.asarray(th))
    np.savez(out, th=np.asarray(th), rounds=done, hist=np.array(hist, dtype=object), x=np.asarray(x), key=np.asarray(jax.random.key_data(key)), step=step,
             iterates=np.array(its), rs=rs, crystal=crystal, **{k: np.asarray(v) for k, v in Pd.items()})
if os.path.exists(out) and os.environ.get("MORE") == "1":
    z = np.load(out, allow_pickle=True); th = z["th"]; done = int(z["rounds"]); hist = list(z["hist"]); its = list(z["iterates"])
    x = jnp.asarray(z["x"]); key = jax.random.wrap_key_data(jnp.asarray(z["key"], jnp.uint32)); step = float(z["step"]); print("resume round", done, flush=True)
else:
    if os.environ.get("INIT"):
        z = np.load(os.environ["INIT"]); Pi = {k: np.array(z[k] if k in z.files else P0[k], float) for k in P0}
        tb = float(os.environ.get("TBSCALE", 1.0))
        if os.environ.get("TBINIT"):
            rngi = np.random.default_rng(seed0 + 7)
            for k in ("fs", "f0", "fv", "ft"):
                if np.all(np.asarray(Pi[k]) == 0): Pi[k] = float(os.environ["TBINIT"]) * rngi.choice([-1.0, 1.0], size=np.shape(Pi[k]))
        for k in ("fs", "f0", "fv", "ft"): Pi[k] = Pi[k] * tb
        th = ravel_pytree({k: jnp.asarray(Pi[k], float) for k in P0})[0]
    else:
        Pinit = {k: np.array(v, float) for k, v in P0.items()}
        if os.environ.get("TBINIT"):
            rngi = np.random.default_rng(seed0 + 7)
            for k in ("fs", "f0", "fv", "ft"):
                Pinit[k] = float(os.environ["TBINIT"]) * rngi.choice([-1.0, 1.0], size=np.shape(Pinit[k]))
        if os.environ.get("LA"): Pinit["la"] = np.array(float(os.environ["LA"]))
        th = ravel_pytree({k: jnp.asarray(Pinit[k], float) for k in P0})[0]
    done = 0; hist = []; its = []
    key = jax.random.key(seed0)
    if os.environ.get("START", "uniform") == "uniform":
        x = (jax.random.uniform(key, (chains, b.N, 3)) @ A_rs).reshape(chains, NC)
    else:
        frac = float(os.environ["START"]); k1, k2 = jax.random.split(key)
        x = ((jax.random.uniform(k1, (chains, 1, 3)) + frac * (jax.random.uniform(k2, (chains, b.N, 3)) - 0.5)) @ A_rs).reshape(chains, NC)
    step = 0.1 * C.L
th = jnp.asarray(th); lp = LP_b(th, x)
t0 = time.time()
if done == 0:
    for _ in range(int(os.environ.get("BURN0", 30))): x, lp, key, a = sweep(th, x, lp, key, step)
    step = tune(th, x, lp, key, step)
for it in range(done, done + rounds):
    x, lp, key, xs, acc = sample(th, x, lp, key, 2, draws, 2, step)
    X = xs.reshape(-1, NC)
    dt, E, nk, npar, Sn, scale = sr_dir(th, X)
    Oc_ = np.asarray(O_b(th, X)); Oc_ = (Oc_ - Oc_.mean(0)) * MASK
    q = np.quantile(np.abs(Oc_ @ dt), .999)          # size of the change in log|psi| (99.9th percentile)
    snorm = float(np.sqrt(max((dt * scale) @ Sn @ (dt * scale), 0)))   # sqrt(dx^T S dx), S in original units
    r0 = min(1.0, capstep / max(q, 1e-12), capsr / max(snorm, 1e-12))
    lp0 = np.asarray(LP_b(th, X))
    m0 = E.mean(); c0 = E.reshape(chains, -1).mean(1); se0 = c0.std(ddof=1) / np.sqrt(chains)
    accepted = None; notes = []
    for sc in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125):
        thn = th + sc * r0 * jnp.asarray(dt)
        lpn = np.asarray(LP_b(thn, X)); En = np.asarray(E_b(thn, X))
        ok = np.isfinite(En) & np.isfinite(lpn)
        if ok.mean() < 0.99: notes.append(f"{sc}:nonfinite"); continue
        En2 = np.where(ok, En, 0.0); lw = np.where(ok, 2 * (lpn - lp0), -700.0)
        m, ess, se = wmean_se(En2, lw, chains)
        notes.append(f"{sc}:E{m:.1f}:ess{ess:.2f}")
        if ess > 0.5 and m < m0 - 0.0 * se:
            accepted = (thn, sc, m, ess); break
    its.append(np.asarray(th))
    if accepted is not None:
        th = accepted[0]
    lp = LP_b(th, x)
    for _ in range(reeq): x, lp, key, a = sweep(th, x, lp, key, step)
    if acc < 0.35 or acc > 0.65: step = tune(th, x, lp, key, step); lp = LP_b(th, x)
    hist.append((float(m0), float(se0), float(E.std()), float(q), float(r0), accepted[1] if accepted else 0.0, snorm))
    save(th, it + 1, hist, x, key, step, its)
    tb = unravel(th); tbm = max(float(np.max(np.abs(np.asarray(tb[k])))) for k in ("fs", "f0", "fv", "ft"))
    print(f"round {it+1:3d} E {m0:11.2f} +- {se0:6.2f} sd {E.std():7.0f} modes {nk}/{npar} q {q:.4f} sn {snorm:.3f} r0 {r0:.2e} "
          f"{'acc x'+str(accepted[1]) if accepted else 'REJECT'} [{' '.join(notes)}] tb {tbm:.3f} acc {acc:.2f} [{time.time()-t0:.0f}s]", flush=True)
    if time.time() - t0 > MAXSEC:
        print("time limit reached, checkpoint saved", flush=True); break
