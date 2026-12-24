
"""Checkpointed Metropolis + standardized SR for symmetry-tied CI x Jastrow x backflow x capped 3-body (pol7c, exact Ewald).
python train3.py rs out.npz rounds cifile.npz [ndet]
env: CHAINS DRAWS THIN BURN SEED DAMP(0.05) RATE(1) CAP(0.01) CHUNK FREE INIT MORE MAXSEC REEQ(20) CUSP BCUSP
cifile: output of shells.py (D, c, shell). ndet: keep the first ndet determinants (shell boundary)."""
import os, sys, time, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pol7c as p, jax, jax.numpy as jnp
from jax.flatten_util import ravel_pytree

rs = float(sys.argv[1]); out = sys.argv[2]; rounds = int(sys.argv[3])
cif = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != "none" else None
ndet = int(sys.argv[5]) if len(sys.argv) > 5 else 0
MAXSEC = float(os.environ.get("MAXSEC", 1e9))
chains = int(os.environ.get("CHAINS", 128)); draws = int(os.environ.get("DRAWS", 8)); thin = int(os.environ.get("THIN", 3)); burn = int(os.environ.get("BURN", 2))
seed0 = int(os.environ.get("SEED", 1)); damp = float(os.environ.get("DAMP", 0.05)); rate = float(os.environ.get("RATE", 1.0)); capstep = float(os.environ.get("CAP", 0.01))
reeq = int(os.environ.get("REEQ", 20)); CH = int(os.environ.get("CHUNK", 128))
C = p.Cell(rs)
ci = None
if cif:
    z0 = np.load(cif); Dd, cc, sh = z0["D"], z0["c"], z0["shell"]
    if ndet: Dd, cc, sh = Dd[:ndet], cc[:ndet], sh[:ndet]
    cc = cc / np.linalg.norm(cc); nsh = int(sh.max()) + 1
    C.c0 = jnp.asarray(cc); C.shell = jnp.asarray(sh)
    ci = p.make_ci(z0["K"], Dd)
P0 = p.init(None)
if cif: P0["c"] = cc; P0["cs"] = np.ones(nsh)
FREE = os.environ.get("FREE", "u h p flow cusp cs" + (" f0 fs fv ft" if os.environ.get("THREE", "0") == "1" else "")).split()
MASK = ravel_pytree({k: jnp.full(np.shape(v), float(k in FREE)) for k, v in P0.items()})[0]
flat0, unravel = ravel_pytree({k: jnp.asarray(v, float) for k, v in P0.items()})

lp_one = lambda th, z: p.logpsi(C, unravel(th), z.reshape(p.N, 3), ci)
loc = p.make_local(C, ci)
def e_one(th, z):
    E, lp = loc(unravel(th), z); return E.real, lp.real
E_b0 = jax.jit(jax.vmap(e_one, (None, 0))); LP_b = jax.jit(jax.vmap(lambda th, z: lp_one(th, z).real, (None, 0)))
O_b0 = jax.jit(jax.vmap(jax.grad(lambda t, z: lp_one(t, z).real), (None, 0)))
def _chunk(f, th, X, cat):
    if not CH or len(X) <= CH: return np.asarray(f(th, X)) if cat is np.concatenate else tuple(np.asarray(a) for a in f(th, X))
    return cat([f(th, X[i:i + CH]) for i in range(0, len(X), CH)])
E_b = lambda th, X: _chunk(E_b0, th, X, lambda l: tuple(np.concatenate([np.asarray(a[i]) for a in l]) for i in range(2)))
O_b = lambda th, X: _chunk(O_b0, th, X, lambda l: np.concatenate([np.asarray(a) for a in l]))

def sweep(th, x, lp, key, step):
    acc_tot = 0.
    for j in range(p.N):
        key, k1, k2 = jax.random.split(key, 3)
        prop = x.reshape(-1, p.N, 3).at[:, j].add(step * jax.random.normal(k1, (len(x), 3)))
        prop = jnp.mod(prop, C.L).reshape(-1, 21)
        l2 = LP_b(th, prop); u = jnp.log(jax.random.uniform(k2, (len(x),))) < 2 * (l2 - lp)
        x = jnp.where(u[:, None], prop, x); lp = jnp.where(u, l2, lp); acc_tot += u.mean()
    return x, lp, key, acc_tot / p.N
sweep = jax.jit(sweep)

def tune(th, x, lp, key, step, rounds_=8):
    a = 0.5
    for _ in range(rounds_):
        accs = []
        for _ in range(4): x, lp, key, a_ = sweep(th, x, lp, key, step); accs.append(float(a_))
        a = np.mean(accs)
        if 0.45 <= a <= 0.55: break
        step *= float(np.clip((a / 0.5) ** 1.5, 0.5, 2.0)) if a > 0 else 0.5
    return x, lp, key, step, a

def sr_step(th, X, chains, h=1e-3, seed=0):
    E, _ = E_b(th, X); E = np.asarray(E); O = np.asarray(O_b(th, X)); n = len(X)
    rng = np.random.default_rng(seed); u = rng.normal(size=X.shape); u /= np.sqrt((u * u).sum(1))[:, None]
    dO = (np.asarray(O_b(th, X + h * u)) - np.asarray(O_b(th, X - h * u))) / (2 * h)
    K = C.K
    md = np.median(E); s = 1.4826 * np.median(np.abs(E - md)) + 1e-12; ec = np.clip(E, md - 10 * s, md + 10 * s)
    Oc = O - O.mean(0)
    # standardized parameter coordinates: O_k / std(O_k)
    sc = Oc.std(0); sc = np.where(sc > 1e-10 * max(sc.max(), 1e-30), sc, np.inf)   # dead parameters: no move
    Os = Oc / sc; dOs = dO / sc
    f = (Os * (ec - ec.mean())[:, None]).mean(0)
    F = Os * (ec - ec.mean())[:, None]; Fc = F.reshape(chains, -1, F.shape[1]).mean(1)
    S = Os.T @ Os / n; r = (dO * dO).sum(1) / ((dO * dO).mean(0).sum() + 1e-30); keep = r < np.quantile(r, .999); dOs = dOs[keep]
    G = K * dOs.T @ dOs / len(dOs)
    A = G + damp * K * S; dd = np.sqrt(np.diag(A)) + 1e-12
    l, Q = np.linalg.eigh(A / dd[:, None] / dd); y = Q.T @ (f / dd); sy = (Fc / dd @ Q).std(0) / np.sqrt(chains)
    dts = -Q @ (y / np.maximum(l, 1e-7) * np.maximum(0, 1 - (sy / (y + 1e-30))**2)) / dd
    dt = dts / sc
    dt = np.where(np.isfinite(dt), dt, 0.)
    q = max(np.sqrt(max(dts @ S @ dts, 0)), np.quantile(np.abs(Os @ dts), .999) / 4)
    return dt, q, E

def load_into(z, P0):
    Pi = {}
    for k in P0:
        Pi[k] = np.asarray(z[k], float) if k in z.files else np.asarray(P0[k], float)
        if np.shape(Pi[k]) != np.shape(P0[k]): Pi[k] = np.asarray(P0[k], float)
    return Pi

if os.path.exists(out) and os.environ.get("MORE") == "1":
    z = np.load(out, allow_pickle=True); th = z["th"]; done = int(z["rounds"]); hist = list(z["hist"]); x = jnp.asarray(z["x"]); key = jax.random.wrap_key_data(jnp.asarray(z["key"], jnp.uint32)); step = float(z["step"])
    print("resume round", done, flush=True)
else:
    if os.environ.get("INIT"):
        Pi = load_into(np.load(os.environ["INIT"]), P0)
    else: Pi = {k: np.asarray(v, float) for k, v in P0.items()}
    if cif: Pi["c"] = cc
    th = ravel_pytree({k: jnp.asarray(Pi[k], float) for k in P0})[0]; done = 0; hist = []
    key = jax.random.key(seed0); x = jax.random.uniform(key, (chains, 21)) * C.L; step = 0.1 * C.L
th = jnp.asarray(th)
lp = LP_b(th, x)
t0 = time.time()
for _ in range(30): x, lp, key, a = sweep(th, x, lp, key, step)
x, lp, key, step, a = tune(th, x, lp, key, step)
for it in range(done, done + rounds):
    for _ in range(burn): x, lp, key, a = sweep(th, x, lp, key, step)
    xs = []
    for d in range(draws):
        for _ in range(thin): x, lp, key, a = sweep(th, x, lp, key, step)
        xs.append(np.asarray(x))
    X = np.stack(xs, 1).reshape(-1, 21)
    dt, q, E = sr_step(th, X, chains, seed=seed0 + it)
    dt = dt * np.asarray(MASK)
    rr = rate * min(1, capstep / max(q, 1e-12))
    PMAX = float(os.environ.get("PMAX", 0.05))   # no parameter may move more than PMAX in one update
    mx_ = np.abs(rr * dt).max()
    if mx_ > PMAX: rr *= PMAX / mx_
    c = E.reshape(chains, -1).mean(1)
    hist.append((float(E.mean()), float(c.std(ddof=1) / np.sqrt(chains)), float(E.std()), float(q), float(rr)))
    th = th + rr * jnp.asarray(dt)
    # re-equilibrate after the update: adaptive step to acceptance 0.45-0.55, then REEQ sweeps
    lp = LP_b(th, x)
    x, lp, key, step, acc = tune(th, x, lp, key, step, rounds_=4)
    for _ in range(reeq): x, lp, key, a = sweep(th, x, lp, key, step)
    acc2 = float(a)
    Pd = unravel(th)
    np.savez(out, th=np.asarray(th), rounds=it + 1, hist=np.array(hist), x=np.asarray(x), key=np.asarray(jax.random.key_data(key)), step=step,
             Kci=(len(Dd) if cif else 0), rs=rs, **({"D": Dd, "cs_c": cc, "Kwaves": z0["K"], "shell": sh, "c0": cc} if cif else {}),
             **{k: np.asarray(v) for k, v in Pd.items()})
    P_ = unravel(th); mx = max(float(np.abs(np.asarray(v)).max()) if np.size(v) else 0. for k, v in P_.items())
    print(f"round {it+1:3d} E {E.mean():12.2f} +- {c.std(ddof=1)/np.sqrt(chains):7.2f} sd {E.std():8.0f} q {q:.4f} rate {rr:.3f} acc {acc:.2f}/{acc2:.2f} maxp {mx:.3g} [{time.time()-t0:.0f}s]", flush=True)
    if time.time() - t0 > MAXSEC:
        print("time limit reached, checkpoint saved", flush=True); break
