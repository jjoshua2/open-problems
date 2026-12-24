"""SVD-truncated damped SR + reweighted line search for the polarized bcc64 crystal at rs=125.
usage: python train2.py out.npz rounds ; env INIT CAP DAMP CHAINS DRAWS SEED REEQ MAXSEC MORE CUT
Checkpoints every round to out.npz and ckpt/."""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crys64 as c, crys64_3b as c3, jax, jax.numpy as jnp
out = sys.argv[1]; rounds = int(sys.argv[2]); MAXSEC = float(os.environ.get("MAXSEC", 1e9))
chains = int(os.environ.get("CHAINS", 32)); draws = int(os.environ.get("DRAWS", 8))
seed0 = int(os.environ.get("SEED", 21)); damp = float(os.environ.get("DAMP", 0.04)); cut = float(os.environ.get("CUT", 1e-3))
capstep = float(os.environ.get("CAP", 0.01)); CH = int(os.environ.get("CH", 6)); reeq = int(os.environ.get("REEQ", 8))
C = c3.setup(c.Cell(125.0)); NCb = c.NC
THREE = os.environ.get("THREE", "0") == "1"
UF = c3.unflatten3 if THREE else c.unflatten
loc = c3.make_local3(C) if THREE else c.make_local(C)
E_b = jax.jit(jax.vmap(lambda th, z: loc(UF(th), z)[0], (None, 0)))
lp_one = (lambda th, z: c3.logpsi_one3(C, c3.unflatten3(th), z)[0]) if THREE else (lambda th, z: c.logpsi_one(C, c.unflatten(th), z)[0])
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
def chunks(fn, th, X):
    return np.concatenate([np.asarray(fn(th, X[i:i+CH])) for i in range(0, len(X), CH)])
def tune(th, x, lp, key, step):
    for _ in range(6):
        xx, ll, kk = x, lp, key; accs = []
        for _ in range(6): xx, ll, kk, a = sweep(th, xx, ll, kk, step); accs.append(float(a))
        a = np.mean(accs)
        if a > 0.6: step *= 1.3
        elif a < 0.4: step /= 1.3
        else: break
    return step
def sr_dir(th, X, seed):
    E = chunks(E_b, th, X); O = chunks(O_b, th, X); n = len(X)
    rng = np.random.default_rng(seed); u = rng.normal(size=X.shape); u /= np.sqrt((u * u).sum(1))[:, None]
    h = 1e-3
    dO = np.concatenate([(np.asarray(O_b(th, X[i:i+CH] + h * u[i:i+CH])) - np.asarray(O_b(th, X[i:i+CH] - h * u[i:i+CH]))) / (2 * h) for i in range(0, len(X), CH)])
    md = np.median(E); s = 1.4826 * np.median(np.abs(E - md)) + 1e-12; ec = np.clip(E, md - 10 * s, md + 10 * s)
    Oc = O - O.mean(0); f = -(Oc * (ec - ec.mean())[:, None]).mean(0)   # descent direction of the energy
    S = Oc.T @ Oc / n
    cn = np.ones(Oc.shape[1])
    if os.environ.get("COLNORM", "0") == "1":
        cn = np.sqrt(np.maximum(np.diag(S), 0))
        dead = cn < 1e-8 * cn.max()   # constant / inert parameters (e.g. a global log-psi offset): freeze them
        cn = np.where(dead, 1.0, cn)
        if dead.any(): print("frozen inert params:", np.where(dead)[0].tolist(), flush=True)
        Oc = Oc / cn; S = S / cn[:, None] / cn[None, :]; f = f / cn; dO = dO / cn
        if dead.any():
            Oc[:, dead] = 0.0; S[dead, :] = 0.0; S[:, dead] = 0.0; S[dead, dead] = 1.0; f[dead] = 0.0; dO[:, dead] = 0.0
    r = (dO * dO).sum(1) / ((dO * dO).mean(0).sum() + 1e-30); keep = r < np.quantile(r, .999); dO = dO[keep]
    G = dO.T @ dO / len(dO)
    A = G + damp * S
    l, Q = np.linalg.eigh(S); lmax = l.max(); kept = l > cut * lmax
    # solve in S-eigenbasis, restricting to kept modes; metric A projected
    Qk = Q[:, kept]; Ak = Qk.T @ A @ Qk; fk = Qk.T @ f
    la, Qa = np.linalg.eigh(Ak); la = np.maximum(la, 1e-10 * max(la.max(), 1e-30))
    dt = Qk @ (Qa @ ((Qa.T @ fk) / la))
    return dt / cn, E, S * cn[:, None] * cn[None, :], int(kept.sum())
def save(th, done, hist, x, key, step, lp):
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True); os.makedirs("ckpt", exist_ok=True)
    d = dict(th=np.asarray(th), rounds=done, hist=np.array(hist) if hist else np.zeros((0, 6)), x=np.asarray(x), key=np.asarray(jax.random.key_data(key)), step=step,
             **{k: np.asarray(v) for k, v in c.unflatten(th).items()})
    np.savez(out, **d)
    np.savez(f"ckpt/{os.path.splitext(os.path.basename(out))[0]}_r{done:03d}.npz", **d)
if os.path.exists(out) and os.environ.get("MORE") == "1":
    z = np.load(out); th = z["th"]; done = int(z["rounds"]); hist = [tuple(h) for h in z["hist"]]
    x = jnp.asarray(z["x"]); key = jax.random.wrap_key_data(jnp.asarray(z["key"], jnp.uint32)); step = float(z["step"]); print("resume round", done, flush=True)
else:
    z = np.load(os.environ["INIT"]); th = c.flatten({k: z[k] for k in c.KEYS}) if all(k in z.files for k in c.KEYS) else z["th"]
    if THREE and len(th) == 27: th = c3.init3(th, float(os.environ.get("TBSCALE", 0.05)), int(os.environ.get("TBSEED", 0))); print("init 3-body, nparams", len(th), flush=True)
    done = 0; hist = []
    key = jax.random.key(seed0); x = jnp.asarray((C.sites[None] + 0.05 * C.rs * np.asarray(jax.random.normal(key, (chains, c.N, 3)))).reshape(chains, NCb)); step = 0.15 * C.rs
th = jnp.asarray(th); lp = LP_b(th, x); t0 = time.time()
if done == 0:
    for _ in range(int(os.environ.get("BURN0", 40))): x, lp, key, a = sweep(th, x, lp, key, step)
    step = tune(th, x, lp, key, step); lp = LP_b(th, x)
for it in range(done, done + rounds):
    xs = []
    for d in range(draws):
        for _ in range(2): x, lp, key, a = sweep(th, x, lp, key, step)
        xs.append(x)
    for _ in range(2): x, lp, key, a = sweep(th, x, lp, key, step)
    X = jnp.concatenate(xs, 0)
    dt, E, S, nk = sr_dir(th, X, seed0 + it)
    acc = float(a)
    Oc_ = chunks(O_b, th, X); Oc_ = Oc_ - Oc_.mean(0)
    q = max(np.sqrt(max(dt @ S @ dt, 0)), np.quantile(np.abs(Oc_ @ dt), .999) / 4)
    rmax = min(1.0, capstep / max(q, 1e-12))
    pcap = float(os.environ.get("PCAP", 0))
    if pcap > 0: rmax = min(rmax, pcap / max(np.abs(dt).max(), 1e-12))
    lp0 = chunks(LP_b, th, X)
    md = np.median(E); s = 1.4826 * np.median(np.abs(E - md)) + 1e-12; ec = np.clip(E, md - 10 * s, md + 10 * s)
    E0 = ec.mean()
    best = (E0, 0.0, 1.0); trial = []
    for fr in (1.0, 0.5, 0.25):
        rr = rmax * fr; thn = th + rr * jnp.asarray(dt)
        lw = 2 * (chunks(LP_b, thn, X) - lp0); lw -= lw.max(); w = np.exp(lw); w /= w.sum()
        ess = 1.0 / (len(w) * (w ** 2).sum())
        En = chunks(E_b, thn, X); mn = np.median(En); sn = 1.4826 * np.median(np.abs(En - mn)) + 1e-12
        Er = float((w * np.clip(En, mn - 10 * sn, mn + 10 * sn)).sum())
        trial.append((round(rr, 5), round(Er * 1e6 / 64, 2), round(ess, 3)))
        if ess > 0.5 and Er < best[0]: best = (Er, rr, ess)
    Er, rr, ess = best
    cmean = E.reshape(draws, chains).mean(0)
    hist.append((float(E.mean()) * 1e6 / c.N, float(cmean.std(ddof=1) / np.sqrt(chains)) * 1e6 / c.N, float(E.std()) * 1e6 / c.N, float(q), float(rr), float(ess)))
    if rr > 0:
        th = th + rr * jnp.asarray(dt)
    lp = LP_b(th, x)
    for _ in range(reeq): x, lp, key, a = sweep(th, x, lp, key, step)
    if acc < 0.35 or acc > 0.65: step = tune(th, x, lp, key, step); lp = LP_b(th, x)
    save(th, it + 1, hist, x, key, step, lp)
    h = hist[-1]
    print(f"round {it+1:3d} E {h[0]:10.2f} +- {h[1]:6.2f} sd {h[2]:6.1f} modes {nk} q {q:.4f} r {rr:.2e} rewE {Er*1e6/64:.2f} ess {ess:.2f} trials {trial} acc {acc:.2f} [{time.time()-t0:.0f}s]", flush=True)
    if time.time() - t0 > MAXSEC:
        print("time limit reached, checkpoint saved", flush=True); break
